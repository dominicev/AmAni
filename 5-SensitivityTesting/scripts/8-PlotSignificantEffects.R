# 8-PlotSignificantEffects.R — Step 5 simulations: accuracy by organism and sampling
#
# Simulated-data counterpart of 6-GroundTruthTesting/scripts/07_plotSignificantEffects.R
# (same panel style): a green (accurate) to red (inaccurate) gradient behind each
# panel with a semi-transparent white grid over it, boxes for categories and a
# linear fit for continuous variables, grey points = underestimates,
# white = overestimates. Only the SURROGATE model's error is shown.
#
# Two versions of the figure, both on the PROPORTIONAL error:
#   abs_prop_error     |surrogate / truth - 1|  (0 = exact, 0.5 = off by half the
#                      species; gradient green at 0)
#   signed_prop_error   surrogate / truth - 1   (negative = underestimate; gradient
#                      green at 0, red at large |error| either way; dashed line at 0)
# Circles = fill_plants FALSE, triangles = TRUE.
#
# Two sample sets, each drawn as its own figure (sample_sets in PART 2):
#   main           every simulation test EXCEPT the organism-like samples.
#                  Left = accuracy by ORGANISM (true species richness, true
#                  endemism = mean range size of the truth organism; the free
#                  slots hold the legend and data note). Right = accuracy by
#                  SAMPLING PARAMETER (cells sampled, share of species sampled,
#                  sampling evenness, spatial clustering).
#   organism_like  roach-, beetle- and butterfly-like samples only (10 designs
#                  x 4 replicates), on the same panels. True richness and
#                  endemism are not varied (all from the baseline truth), so
#                  those slots carry a note; the organism-like box plot takes the
#                  third slot. Cells, share, evenness and clustering are
#                  measured on these samples and vary TOGETHER across the
#                  designs, so their panels describe the samples rather than
#                  test one factor.
#
# Data (main set): each panel uses ONLY the simulation test that was designed to vary that
# characteristic, so the levels are evenly represented (pooling every sample put
# most runs at one value, e.g. 1,581 of 1,721 runs at the baseline 43,156-species
# truth, which drove the fits):
#   true richness      variRichSampling   (5 truths, 100 - 1e6 species)
#   true endemism      variEndemSampling  (6 truths; mean range size from the
#                      newest output/trueDatasets/endemismSamples.summary_*.csv)
#   number of cells    fewCellBlocks      (5, 10, 20, 40 cells)
#   share of species   fewCellBlocks profiles b-f (0.9, 0.7, 0.5, 0.25, 0.1);
#                      profile a (0.9, even sampling) is left out so 0.9 is not
#                      represented twice
#   sampling evenness  variedSiteEvenness (1, 0.5, 0.1)
#   clustering         MEASURED cell spacing (spacing_ratio: mean nearest-neighbour
#                      distance between sampled cells / the same for random cells;
#                      1 = random), not the design labels. fewCellBlocks only
#                      (medium / high design, ratios 0.03 - 0.9; dashed line at
#                      1 = random). Set sim_clust_add_matches = TRUE to add the
#                      random-sampled samples (variedSiteEvenness,
#                      variEndemSampling, variRichSampling) whose sampling
#                      design is as close to a fewCellBlocks design as those
#                      designs are to each other (rank_design_matches(); on the
#                      2026-12-18 samples: the 50-cell even and low
#                      variedSiteEvenness samples). Off by default: they differ
#                      slightly in design (50 cells, all species sampled) and
#                      carried most of the slope. Organism-like samples are
#                      never used.
# All runs at the baseline settings of run_animal_model: fill_animals = FALSE,
# all three fit parameters, no completeness floor. fill_plants = TRUE is included
# where it is evenly represented: pair_samples() keeps only samples run at both
# fill_plants levels, so every treatment level holds the same samples under
# FALSE and TRUE (each sample contributes one row per level; 10 fewCellBlocks
# samples run only with TRUE are dropped). Panel statistics are bivariate on
# that subset: linear fit (slope, R2, p) or one-way ANOVA (eta2, p).
#
# The earlier version showed only the characteristics significant in one
# multivariable Type III model of all pooled samples. That table is still
# written (sim_variable_importance.csv, as 06_analyseBirdTestAccuracy.R) for
# reference, but it no longer picks the panels: pooled across tests, the design
# variables are unevenly represented. Model-setting effects (range filling, fit
# parameters, completeness floors) are in 9-PlotParameterEffects.R.
#
# Note that n_grid_cells and trueSpeciesRichness are already log-transformed in
# the input tables (5-IDParamSens.2.R).
#
# Output (5-SensitivityTesting/results/p_significant_effects/):
#   sim_significant_effects_<dv>.png / .pdf / .svg                 main set
#   sim_significant_effects_organism_like_<dv>.png / .pdf / .svg   organism-like set
#     (<dv> = abs_prop_error or signed_prop_error)
#   sim_significant_effects_stats.csv  n and test statistics of every set x DV x panel
#   sim_sample_spacing.csv             cell spacing ratio per sample (cache; includes
#                                      the organism-like samples)
#   sim_spacing_design_match.csv       random-sampled samples ranked by match to fewCellBlocks
#   sim_accuracy_data.csv              one row per dataset x fill_plants, DVs and IVs
#   sim_variable_importance.csv        Type III partial eta-squared per DV x IV
#
# Usage (from the project root, after 7-PredictiveModel.R):
#   Rscript 5-SensitivityTesting/scripts/8-PlotSignificantEffects.R

if (!exists("sim_sig_p"))       sim_sig_p       <- 0.05
if (!exists("sim_collinear_r")) sim_collinear_r <- 0.9
# TRUE = add the design-matched random-sampled samples to the clustering panel
if (!exists("sim_clust_add_matches")) sim_clust_add_matches <- FALSE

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
res_dir   <- "./5-SensitivityTesting/results"
truth_dir <- "./5-SensitivityTesting/output/trueDatasets"
out_dir   <- file.path(res_dir, "p_significant_effects")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# =============================================================================
# PART 1: variable importance over all samples (reference table only) ----
# =============================================================================
d <- fread(file.path(res_dir, "p_df_analysis_predictions.csv"))
d[, fill_plants := as.character(as.logical(fill_plants))]
d[, id := basename(input_file)]
message("Rows (model training table): ", nrow(d))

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

fwrite(d[, c("id", "scenario", "test", "organism_group", "fill_plants", "truth_species", "n_species",
             "surr_estimate", "surr_abs_prop_error", "surr_signed_prop_error", iv_all), with = FALSE],
       file.path(out_dir, "sim_accuracy_data.csv"))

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
message("Variable importance (reference table) ...")
vi_ivs <- usable_ivs(d)
message("  IVs used: ", paste(vi_ivs, collapse = ", "))
vi <- rank_vi(d, "surr_abs_prop_error", vi_ivs)
fwrite(vi, file.path(out_dir, "sim_variable_importance.csv"))


# =============================================================================
# PART 2: panel data, one dedicated test per characteristic ----
# =============================================================================
a <- fread(file.path(res_dir, "p_df_analysis.csv"), na.strings = c("", "NA"))
a[, fill_plants := as.character(as.logical(fill_plants))]
a <- a[!is.na(abs_prop_error) &
         fill_plants %in% c("FALSE", "TRUE") &
         as.character(as.logical(fill_animals)) %in% "FALSE" &
         fit_params %in% "amplitude, meanlog, sdlog" &
         is.na(completeness_floor)]
a[, direction := factor(fifelse(bias_prop < 1, "under", "over"), levels = c("under", "over"))]
a[, signed_prop_error := bias_prop - 1]                        # (estimate - truth) / truth
a[, fp_run := fill_plants]                                     # point shape
a[, truth_species := round(exp(trueSpeciesRichness))]          # stored as log
if (anyDuplicated(a[, .(input_file, fill_plants)])) stop("Baseline subset holds a sample more than once per fill_plants level.")
message("Baseline-setting rows: ", nrow(a), " (",
        paste(names(table(a$fill_plants)), table(a$fill_plants), sep = " = ", collapse = ", "), ")")

#' Keep samples run at every fill_plants level
#'
#' Makes fill_plants evenly represented across the treatment levels of a panel:
#' each sample has one row per fill_plants level, so every level of x holds the
#' same samples under both values. Samples run at only one level are dropped.
#'
#' @param dd data.table with input_file, fill_plants and x.
#' @param verbose Logical. Default TRUE.
#' @return Subset of dd.
pair_samples <- function(dd, verbose = TRUE) {
  n_need <- uniqueN(dd$fill_plants)
  cover  <- dd[, .(n_fp = uniqueN(fill_plants), n_row = .N), by = input_file]
  keep_files <- cover[n_fp == n_need & n_row == n_need, input_file]
  out <- dd[input_file %in% keep_files]
  tab <- table(as.character(out$x), out$fill_plants)
  if (ncol(tab) > 1 && any(apply(tab, 1, function(r) length(unique(r)) > 1))) {
    warning("fill_plants is not balanced across treatment levels after pairing.", call. = FALSE)
  }
  if (verbose) message("    [pair] ", length(keep_files), " of ", nrow(cover), " samples kept; rows per fill_plants: ",
                       paste(names(table(out$fill_plants)), table(out$fill_plants), sep = " = ", collapse = ", "))
  out
}

#' True mean range size of each endemism truth organism
#'
#' Reads the newest endemismSamples.summary_*.csv written by
#' 1-SimTruthScenarios.R (the set the 2026-12-18 samples were drawn from) and
#' matches its scenario labels ("very_low") to the sample names ("veryLow").
#'
#' @param truth_dir Folder of the truth datasets and their summaries.
#' @param verbose Logical. Default TRUE.
#' @return data.table with level_key (normalised label), mean_range_size, n_species.
read_endemism_truths <- function(truth_dir, verbose = TRUE) {
  f <- sort(list.files(truth_dir, pattern = "^endemismSamples\\.summary_.*\\.csv$", full.names = TRUE))
  if (!length(f)) stop("No endemismSamples.summary_*.csv in ", truth_dir)
  f <- f[length(f)]
  if (verbose) message("  endemism truths: ", basename(f))
  tr <- fread(f)
  tr[, level_key := tolower(gsub("[^A-Za-z0-9]", "", scenario))]
  tr[, .(level_key, mean_range_size, n_species)]
}
endem_truth <- read_endemism_truths(truth_dir)

# Truth organisms
d_rich <- a[test == "variRichSampling"]
d_rich[, x := log10(truth_species)]
d_endem <- a[test == "variEndemSampling"]
d_endem[, level_key := tolower(gsub("[^A-Za-z0-9]", "", sub("^Endemism\\.([^-]+)-.*", "\\1", scenario)))]
d_endem <- merge(d_endem, endem_truth, by = "level_key", all.x = TRUE, suffixes = c("", "_truth"))
if (anyNA(d_endem$mean_range_size_truth)) stop("Endemism sample without a truth row: ",
                                               paste(d_endem[is.na(mean_range_size_truth), scenario], collapse = ", "))
if (any(d_endem$n_species_truth != d_endem$truth_species)) warning("Endemism truth richness differs from the summary.")
d_endem[, x := mean_range_size_truth]
d_org <- a[organism_group %in% c("roach", "beetle", "butterfly")]
d_org[, x := factor(organism_group, levels = c("roach", "beetle", "butterfly"),
                    labels = c("Roach-like", "Beetle-like", "Butterfly-like"))]

# Sampling parameters (fewCellBlocks design: n<cells><profile>-fewCellBlocks)
d_block <- a[test == "fewCellBlocks"]
d_block[, n_sites_design := as.numeric(sub("^n([0-9]+).*", "\\1", scenario))]
d_block[, profile := sub("^n[0-9]+([a-z]).*", "\\1", scenario)]
d_cells <- copy(d_block)[, x := log10(n_sites_design)]
d_share <- d_block[profile != "a"][, x := prop_species]

# ── Spatial clustering: measured cell spacing instead of the design labels ─────
# The design labels (low / medium / high, NA = random) are categories of the
# sampler, and fewCellBlocks only used medium and high. The spacing ratio
# measures how clustered each sample's cells actually are:
#   spacing_ratio = mean nearest-neighbour distance between the sampled cells /
#                   mean of the same for the same number of cells drawn at random
#                   from the whole grid
# (1 = random, < 1 = clustered, > 1 = more even than random; a Clark-Evans-type
# ratio, comparable across numbers of cells).
spacing_cache <- file.path(out_dir, "sim_sample_spacing.csv")
samp_dir      <- "./5-SensitivityTesting/output/sampleDatasets_abund"

#' Cell spacing ratio of each sample
#'
#' Cell centroids come from the cellGeometry.*.rds grids written by
#' 1-SimTruthScenarios.R (union of all of them; the full grid has 10,673 cells).
#' The random expectation for n cells is the mean nearest-neighbour distance of
#' n_random_draws draws of n cells from the whole grid (30 draws for n > 500,
#' where it barely varies). Results are cached in cache_file; only samples not
#' yet in the cache are computed.
#'
#' @param input_files Character. Sample file names (input_file column).
#' @param samp_dir Folder holding the sample .RData files.
#' @param truth_dir Folder holding cellGeometry.*.rds.
#' @param cache_file CSV cache path.
#' @param n_random_draws Integer. Random draws per number of cells. Default 200.
#' @param seed Integer. RNG seed for the random expectation. Default 4318.
#' @param verbose Logical. Default TRUE.
#' @return data.table: input_file, n_cells, obs_nn_km, exp_nn_km, spacing_ratio,
#'   n_random_draws, seed.
compute_sample_spacing <- function(input_files, samp_dir, truth_dir, cache_file,
                                   n_random_draws = 200, seed = 4318, verbose = TRUE) {
  cached <- if (file.exists(cache_file)) fread(cache_file) else NULL
  todo   <- setdiff(unique(input_files), cached$input_file)
  if (!length(todo)) {
    if (verbose) message("  spacing: all ", length(unique(input_files)), " samples in ", basename(cache_file))
    return(cached[input_file %in% input_files])
  }
  if (verbose) message("  spacing: computing ", length(todo), " sample(s) ...")

  # Grid centroids (km), union of every cellGeometry file
  geo_files <- list.files(truth_dir, pattern = "^cellGeometry\\..*\\.rds$", full.names = TRUE)
  if (!length(geo_files)) stop("No cellGeometry.*.rds in ", truth_dir)
  xy_all <- unique(rbindlist(lapply(geo_files, function(f) {
    g  <- sf::st_as_sf(readRDS(f))
    xy <- sf::st_coordinates(suppressWarnings(sf::st_centroid(sf::st_geometry(g)))) / 1000
    data.table(grid_id = g$grid_id, x_km = xy[, 1], y_km = xy[, 2])
  })), by = "grid_id")
  if (verbose) message("    grid cells: ", nrow(xy_all))

  # Mean distance from each point to its nearest neighbour
  mean_nn <- function(xy) {
    if (nrow(xy) < 2) return(NA_real_)
    dm <- as.matrix(dist(xy)); diag(dm) <- Inf
    mean(apply(dm, 1, min))
  }

  # Observed spacing of each sample's distinct cells
  obs <- rbindlist(lapply(todo, function(f) {
    e  <- new.env(); nm <- load(file.path(samp_dir, f), envir = e)
    ids <- unique(get(nm[1], envir = e)$grid_id)
    xy  <- xy_all[match(ids, grid_id), .(x_km, y_km)]
    if (anyNA(xy$x_km)) warning(f, ": ", sum(is.na(xy$x_km)), " cell(s) not in the grid", call. = FALSE)
    data.table(input_file = f, n_cells = length(ids), obs_nn_km = mean_nn(as.matrix(na.omit(xy))))
  }))

  # Random expectation per number of cells
  set.seed(seed)
  xy_mat <- as.matrix(xy_all[, .(x_km, y_km)])
  expect <- rbindlist(lapply(sort(unique(obs$n_cells)), function(n) {
    reps <- if (n > 500) 30 else n_random_draws
    data.table(n_cells = n, exp_nn_km = mean(replicate(reps, mean_nn(xy_mat[sample(nrow(xy_mat), n), , drop = FALSE]))))
  }))
  new_rows <- merge(obs, expect, by = "n_cells")
  new_rows[, `:=`(spacing_ratio = obs_nn_km / exp_nn_km, n_random_draws = n_random_draws, seed = seed)]
  out <- rbind(cached, new_rows[, .(input_file, n_cells, obs_nn_km, exp_nn_km, spacing_ratio, n_random_draws, seed)],
               fill = TRUE)
  fwrite(out, cache_file)
  if (verbose) message("    cached in ", cache_file)
  out[input_file %in% input_files]
}

#' Distance of each candidate sample to the nearest fewCellBlocks design
#'
#' Sampling design of a sample = number of cells and true richness (log10,
#' both scaled by the SD of log10 cells across the fewCellBlocks designs), share
#' of species sampled and sampling evenness (each scaled by its SD across the
#' designs). A candidate matches when it is no further from the nearest design
#' than the designs are from each other (max nearest-neighbour distance among
#' the designs).
#'
#' @param cand data.table of candidate samples: input_file, scenario, n_cells,
#'   prop_species, sampling_evenness, truth_species.
#' @param design data.table of the fewCellBlocks designs, same columns.
#' @param verbose Logical. Default TRUE.
#' @return cand with match_dist, cutoff and matched (logical), ordered by match_dist.
rank_design_matches <- function(cand, design, verbose = TRUE) {
  s_cells <- sd(log10(design$n_cells))
  s_prop  <- sd(design$prop_species)
  s_even  <- sd(design$sampling_evenness)
  dist_to <- function(a, B) {
    sqrt(((log10(a$n_cells) - log10(B$n_cells)) / s_cells)^2 +
           ((a$prop_species - B$prop_species) / s_prop)^2 +
           ((a$sampling_evenness - B$sampling_evenness) / s_even)^2 +
           ((log10(a$truth_species) - log10(B$truth_species)) / s_cells)^2)
  }
  cutoff <- max(vapply(seq_len(nrow(design)), function(i) min(dist_to(design[i], design[-i])), numeric(1)))
  cand <- copy(cand)
  cand[, match_dist := vapply(seq_len(.N), function(i) min(dist_to(cand[i], design)), numeric(1))]
  cand[, `:=`(cutoff = cutoff, matched = match_dist <= cutoff)]
  if (verbose) message("  design match: ", sum(cand$matched), " of ", nrow(cand),
                       " random-sampled samples within ", round(cutoff, 2), " of a fewCellBlocks design")
  cand[order(match_dist)]
}

# Spacing of fewCellBlocks, the random-sampled tests and the organism-like
# samples (the last only for the organism-like figure; they are never matched
# to the fewCellBlocks design)
org_groups  <- c("roach", "beetle", "butterfly")
clust_tests <- c("fewCellBlocks", "variedSiteEvenness", "variEndemSampling", "variRichSampling")
spacing <- compute_sample_spacing(unique(a[test %in% clust_tests | organism_group %in% org_groups, input_file]),
                                  samp_dir, truth_dir, spacing_cache)
samp_design <- merge(unique(a[test %in% clust_tests, .(input_file, test, scenario, prop_species,
                                                        sampling_evenness = as.numeric(sampling_evenness),
                                                        truth_species)]),
                     spacing[, .(input_file, n_cells, spacing_ratio)], by = "input_file")
design_pts <- unique(samp_design[test == "fewCellBlocks", .(n_cells, prop_species, sampling_evenness, truth_species)])
matches <- rank_design_matches(samp_design[test != "fewCellBlocks"], design_pts)
fwrite(matches, file.path(out_dir, "sim_spacing_design_match.csv"))
print(matches[, .(scenario, n_cells, prop_species, sampling_evenness, truth_species,
                  spacing_ratio = round(spacing_ratio, 2), match_dist = round(match_dist, 2), matched)])

# Panel data: fewCellBlocks only by default. The matched random-sampled samples
# (sim_clust_add_matches = TRUE) sit at the random end but differ slightly in
# design (50 cells, all species sampled) and carried most of the slope, so they
# are left out; the ranking is still written for reference.
clust_files <- samp_design[test == "fewCellBlocks", input_file]
if (sim_clust_add_matches) clust_files <- c(clust_files, matches[matched == TRUE, input_file])
d_clust <- a[input_file %in% clust_files]
d_clust <- merge(d_clust, spacing[, .(input_file, spacing_ratio)], by = "input_file")
d_clust[, x := spacing_ratio]
clust_note <- if (sim_clust_add_matches) {
  paste0("spacing of fewCellBlocks plus the random-\nsampled samples that match its design\n(",
         sum(matches$matched), " of ", nrow(matches), ").")
} else "spacing of the fewCellBlocks samples."
d_even  <- a[test == "variedSiteEvenness"][, x := as.numeric(sampling_evenness)]

# fill_plants = TRUE is included wherever it pairs with FALSE on the same samples
for (nm in c("d_rich", "d_endem", "d_org", "d_cells", "d_share", "d_clust", "d_even")) {
  message(sprintf("  %-8s", nm))
  assign(nm, pair_samples(get(nm)))
}

# ── Organism-like samples: same parameters, their own figure ───────────────────
# All 40 roach-, beetle- and butterfly-like samples (10 designs x 4 replicates)
# come from the baseline truth, so true richness and endemism are not varied.
# Cells, share of species, evenness and clustering vary TOGETHER across their
# 10 designs, so these panels describe the samples rather than test one factor.
d_o <- merge(a[organism_group %in% org_groups],
             spacing[, .(input_file, n_cells_sampled = n_cells, spacing_ratio)], by = "input_file")
d_o <- pair_samples(d_o[, x := input_file])                  # x set per panel below
o_cells <- copy(d_o)[, x := log10(n_cells_sampled)]
o_share <- copy(d_o)[, x := prop_species]
o_even  <- copy(d_o)[, x := as.numeric(sampling_evenness)]
o_clust <- copy(d_o)[, x := spacing_ratio]
o_truth <- unique(d_o$truth_species)

# ── Panel specs per sample set ──────────────────────────────────────────────────
specs_main <- list(
  true_richness = list(dd = d_rich, type = "num", title = "True Species\nRichness",
                       xlab = "True species richness (log scale)",
                       x_breaks = 2:6, x_labels = c("100", "1K", "10K", "100K", "1M")),
  true_endemism = list(dd = d_endem, type = "num", title = "True Endemism\n(Mean Range Size)",
                       xlab = "True mean range size (cells)"),
  n_cells       = list(dd = d_cells, type = "num", title = "Number of\nCells Sampled",
                       xlab = "Cells sampled (log scale)",
                       x_breaks = log10(c(5, 10, 20, 40)), x_labels = c("5", "10", "20", "40")),
  share_species = list(dd = d_share, type = "num", title = "Share of Species\nSampled",
                       xlab = "Species sampled / true species"),
  evenness      = list(dd = d_even, type = "num", title = "Sampling\nEvenness",
                       xlab = "Evenness of records (1 = even)"),
  clustering    = list(dd = d_clust, type = "num", title = "Spatial\nClustering",
                       xlab = "Cell spacing / random (1 = random)", x_ref = 1))
specs_org <- list(
  true_richness = list(type = "note", title = "True Species\nRichness",
                       text = paste0("Not varied:\nevery organism-like sample\nwas drawn from the\nbaseline truth (",
                                     format(o_truth, big.mark = ","), " species)")),
  true_endemism = list(type = "note", title = "True Endemism\n(Mean Range Size)",
                       text = "Not varied:\nevery organism-like sample\nwas drawn from the\nbaseline truth"),
  organism_like = list(dd = d_org, type = "cat", title = "Organism-like\nSamples",
                       xlab = "Sampling profile modelled on"),
  n_cells       = list(dd = o_cells, type = "num", title = "Number of\nCells Sampled",
                       xlab = "Cells sampled (log scale)",
                       x_breaks = log10(c(20, 100, 300, 1000, 2000)),
                       x_labels = c("20", "100", "300", "1,000", "2,000")),
  share_species = list(dd = o_share, type = "num", title = "Share of Species\nSampled",
                       xlab = "Species sampled / true species"),
  evenness      = list(dd = o_even, type = "num", title = "Sampling\nEvenness",
                       xlab = "Evenness of records (1 = even)"),
  clustering    = list(dd = o_clust, type = "num", title = "Spatial\nClustering",
                       xlab = "Cell spacing / random (1 = random)", x_ref = 1))

# Left block = 2 x 2 slots (row 1, row 2); "legend" / "note" / "legend_note"
# are the legend and data-note grobs.
note_main <- paste0("Each panel uses only the simulation test\n",
                    "that varied that characteristic, at the\n",
                    "baseline settings (fill_animals = FALSE,\n",
                    "all three fit parameters, no completeness\n",
                    "floor). Both fill_plants levels, run on\n",
                    "the same samples: one point per sample\n",
                    "and fill_plants level. Organism-like samples\n",
                    "are excluded (own figure). Clustering:\n",
                    "measured ", clust_note)
note_org <- paste0("Organism-like samples only (10 designs\n",
                   "x 4 replicates), baseline settings, both\n",
                   "fill_plants levels. Cells, share of species,\n",
                   "evenness and clustering vary together\n",
                   "across the designs, so the panels are\n",
                   "not independent tests.")
sample_sets <- list(
  main          = list(specs = specs_main, file_tag = "", note = note_main,
                       left = c("true_richness", "true_endemism", "legend", "note")),
  organism_like = list(specs = specs_org, file_tag = "organism_like_", note = note_org,
                       left = c("true_richness", "true_endemism", "organism_like", "legend_note")))
block_right <- c("n_cells", "share_species", "evenness", "clustering")


# =============================================================================
# PART 3: figure ----
# =============================================================================
dv_versions <- list(
  abs_prop_error    = list(col = "abs_prop_error", signed = FALSE,
                           ylab = "Surrogate model\nAbsolute proportional error"),
  signed_prop_error = list(col = "signed_prop_error", signed = TRUE,
                           ylab = "Surrogate model\nSigned proportional error"))

# ── Panel style (as 07_plotSignificantEffects.R) ────────────────────────────────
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
dir_fill <- scale_fill_manual(values = c(under = "grey45", over = "white"),
                              labels = c(under = "Under-estimated gamma richness",
                                         over = "Over-estimated gamma richness"),
                              name = NULL, drop = FALSE)
fp_shape <- scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 24),
                               labels = c("FALSE" = "Plant ranges not filled",
                                          "TRUE" = "Plant ranges filled"),
                               name = NULL, drop = FALSE)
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

#' One panel: box plot (categorical x), linear fit (continuous x) or a text note
#'
#' @param spec One entry of a sample set's specs (dd, type, title, xlab, ...;
#'   type "note" = text panel for a parameter not varied in that set).
#' @param key Panel name (for the stats table).
#' @param ctx List: dv, y_col, y_lim (shared y limits), signed.
#' @return list(plot, stats); stats is NULL for a note panel.
make_panel <- function(spec, key, ctx) {
  if (spec$type == "note") {
    p <- ggplot() + annotate("text", x = 0.5, y = 0.5, label = spec$text, size = 3.8,
                             colour = "grey30", lineheight = 1) +
      scale_x_continuous(limits = c(0, 1)) + scale_y_continuous(limits = c(0, 1)) +
      labs(title = spec$title, x = " ") + panel_theme + theme(axis.text = element_blank())
    return(list(plot = p, stats = NULL))
  }
  dd <- copy(spec$dd)[!is.na(x) & !is.na(get(ctx$y_col))]
  dd[, y := as.numeric(get(ctx$y_col))]
  y_br <- inner_breaks(ctx$y_lim)
  base <- c(list(bg_layer(ctx$y_lim, ctx$signed)))
  fp_lab <- paste(sort(unique(dd$fp_run)), collapse = "+")

  if (spec$type == "num") {
    sm <- summary(lm(y ~ x, data = dd))
    st <- data.table(dv = ctx$dv, panel = key, type = "lm", n = nrow(dd), fill_plants = fp_lab,
                     eta2 = sm$r.squared, F_value = sm$fstatistic[1], p_value = coef(sm)[2, 4],
                     slope = coef(sm)[2, 1], r2 = sm$r.squared)
    lab <- sprintf("slope = %s,  R2 = %.3f,  p = %s  |  n = %d", signif(coef(sm)[2, 1], 3), sm$r.squared,
                   format.pval(coef(sm)[2, 4], digits = 2), nrow(dd))
    x_rng <- range(c(dd$x, spec$x_ref))                       # keep the reference line in view
    x_lim <- x_rng + c(-1, 1) * 0.05 * diff(x_rng)
    x_br  <- if (is.null(spec$x_breaks)) inner_breaks(x_lim) else spec$x_breaks
    x_lb  <- if (is.null(spec$x_labels)) waiver() else spec$x_labels
    p <- ggplot(dd, aes(x, y)) + base + grid_layers(y_br, x_br)
    if (ctx$signed) p <- p + geom_hline(yintercept = 0, linetype = "dashed", colour = "grey20", linewidth = 0.5)
    # Optional x reference (e.g. spacing ratio 1 = random cell placement)
    if (!is.null(spec$x_ref)) p <- p + geom_vline(xintercept = spec$x_ref, linetype = "dashed",
                                                  colour = "grey20", linewidth = 0.5)
    p <- p +
      geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey40", alpha = 0.35, linewidth = 0.7) +
      geom_point(aes(fill = direction, shape = fp_run), colour = "grey15", size = 1.8, alpha = 0.85) +
      scale_x_continuous(breaks = x_br, labels = x_lb) +
      coord_cartesian(xlim = x_lim, ylim = ctx$y_lim, expand = FALSE)
  } else {
    dd <- dd[, x := droplevels(x)]
    an  <- anova(lm(y ~ x, data = dd))
    eta <- an[["Sum Sq"]][1] / sum(an[["Sum Sq"]])
    st  <- data.table(dv = ctx$dv, panel = key, type = "anova", n = nrow(dd), fill_plants = fp_lab,
                      eta2 = eta, F_value = an[["F value"]][1], p_value = an[["Pr(>F)"]][1],
                      slope = NA_real_, r2 = NA_real_)
    lab <- sprintf("eta2 = %.3f,  p = %s  |  n = %d", eta, format.pval(an[["Pr(>F)"]][1], digits = 2), nrow(dd))
    p <- ggplot(dd, aes(x, y)) + base + grid_layers(y_br)
    if (ctx$signed) p <- p + geom_hline(yintercept = 0, linetype = "dashed", colour = "grey20", linewidth = 0.5)
    p <- p +
      geom_boxplot(fill = "white", colour = "grey20", outlier.shape = NA, width = 0.6, fatten = 0) +
      stat_summary(fun = median, geom = "crossbar", width = 0.6, linetype = "dashed", linewidth = 0.6, fatten = 1) +
      stat_summary(fun = mean, geom = "crossbar", width = 0.3, linewidth = 1.1, fatten = 1) +
      geom_jitter(aes(fill = direction, shape = fp_run), colour = "grey15", width = 0.15, height = 0,
                  size = 1.6, alpha = 0.85) +
      coord_cartesian(xlim = c(0.4, nlevels(dd$x) + 0.6), ylim = ctx$y_lim, expand = FALSE)
  }
  p <- p + annotate("label", x = -Inf, y = Inf, hjust = 0, vjust = 1, size = 2.4, label.size = 0,
                    fill = adjustcolor("white", 0.6), label = lab) +
    dir_fill + fp_shape + scale_y_continuous(breaks = y_br) +
    labs(title = spec$title, x = spec$xlab) + panel_theme
  list(plot = p, stats = st)
}

#' Build, draw and save one version of the figure for one sample set
#'
#' Layout: header row, then two rows of four panel slots. The left half
#' ("Accuracy by organism") takes the set's `left` slots (panels, "legend",
#' "note" or "legend_note"). The right half ("Accuracy by sampling parameter")
#' always shows cells, share of species, evenness and clustering.
#'
#' @param dv_name Name in dv_versions ("abs_prop_error" or "signed_prop_error").
#' @param set_name Name in sample_sets ("main" or "organism_like").
#' @param verbose Logical. Default TRUE.
#' @return data.table of panel statistics (with the sample-set name).
plot_significant_effects <- function(dv_name, set_name, verbose = TRUE) {
  dv_spec <- dv_versions[[dv_name]]
  set     <- sample_sets[[set_name]]
  if (verbose) message("== ", set_name, " / ", dv_name, " ==")
  keys <- names(set$specs)
  # One y-scale shared by every panel, from the rows the panels show
  y_all <- unlist(lapply(keys, function(k) set$specs[[k]]$dd[[dv_spec$col]]))
  y_lim <- if (dv_spec$signed) {
    span <- diff(range(y_all, na.rm = TRUE))
    c(min(y_all, na.rm = TRUE) - 0.04 * span, max(y_all, na.rm = TRUE) + 0.18 * span)
  } else c(0, max(y_all, na.rm = TRUE) * 1.18)
  ctx <- list(dv = dv_name, y_col = dv_spec$col, y_lim = y_lim, signed = dv_spec$signed)
  panels <- lapply(setNames(keys, keys), function(k) make_panel(set$specs[[k]], k, ctx))
  g <- lapply(panels, function(pn) ggplotGrob(pn$plot))

  # Legend and data note for the free slot(s) of the organism block
  leg_dat <- data.frame(x = 1:2, y = 1, direction = factor(c("under", "over"), levels = c("under", "over")),
                        fp_run = c("FALSE", "TRUE"))
  leg_plot <- ggplot(leg_dat, aes(x, y, fill = direction, shape = fp_run)) +
    geom_point(size = 5, stroke = 1.2) + dir_fill + fp_shape +
    guides(fill  = guide_legend(order = 1, override.aes = list(shape = 21, size = 5)),
           shape = guide_legend(order = 2, override.aes = list(fill = "grey70", size = 4))) +
    theme_void() + theme(legend.position = "bottom", legend.direction = "vertical", legend.box = "vertical",
                         legend.text = element_text(face = "bold", size = 12))
  leg_gt <- ggplotGrob(leg_plot)                               # the guide grob itself, so it centres in its slot
  leg_i  <- which(grepl("guide-box", leg_gt$layout$name) &
                    !vapply(leg_gt$grobs, inherits, logical(1), "zeroGrob"))[1]
  g$legend <- leg_gt$grobs[[leg_i]]
  g$note   <- textGrob(set$note, gp = gpar(fontsize = 10, col = "grey30", lineheight = 1.05))
  g$legend_note <- arrangeGrob(g$legend, g$note, ncol = 1, heights = unit(c(1.2, 1), "null"))

  ylab <- textGrob(dv_spec$ylab, rot = 90, gp = gpar(fontsize = 15, lineheight = 0.95))
  sep  <- linesGrob(x = unit(c(0.5, 0.5), "npc"), y = unit(c(0.03, 0.97), "npc"),
                    gp = gpar(col = "grey60", lwd = 1.2))
  widths <- unit.c(unit(1.3, "cm"), unit(c(1, 1), "null"), unit(0.7, "cm"), unit(c(1, 1), "null"))
  make_row <- function(left2, right2) arrangeGrob(grobs = c(list(ylab), g[left2], list(sep), g[right2]),
                                                  nrow = 1, widths = widths)
  row1 <- make_row(set$left[1:2], block_right[1:2])
  row2 <- make_row(set$left[3:4], block_right[3:4])
  head_gp <- gpar(fontsize = 17, fontface = "bold", col = "grey20")
  head_left <- if (set_name == "organism_like") "Organism-like samples: accuracy by organism" else "Accuracy by organism"
  header <- arrangeGrob(grobs = list(nullGrob(), textGrob(head_left, gp = head_gp), nullGrob(),
                                     textGrob("Accuracy by sampling parameter", gp = head_gp)),
                        nrow = 1, widths = unit.c(unit(1.3, "cm"), unit(2, "null"), unit(0.7, "cm"), unit(2, "null")))
  fig <- arrangeGrob(header, row1, row2, ncol = 1,
                     heights = unit.c(unit(0.9, "cm"), unit(c(1, 1), "null")))

  w <- (1.3 + 0.7) / 2.54 + 4 * 3.8; h <- 2 * 4.4 + 0.9 / 2.54
  stem <- paste0("sim_significant_effects_", set$file_tag, dv_name)
  for (ext in c("png", "pdf", "svg")) {
    f <- file.path(out_dir, paste0(stem, ".", ext))
    switch(ext,
           png = png(f, width = w, height = h, units = "in", res = 150),
           pdf = cairo_pdf(f, width = w, height = h),
           svg = svglite::svglite(f, width = w, height = h))
    grid.newpage(); grid.draw(fig); invisible(dev.off())
  }
  if (verbose) message("  wrote ", file.path(out_dir, paste0(stem, ".png / .pdf / .svg")))
  cbind(sample_set = set_name, rbindlist(lapply(panels, `[[`, "stats")))
}

stats <- rbindlist(lapply(names(sample_sets), function(set_name)
  rbindlist(lapply(names(dv_versions), plot_significant_effects, set_name = set_name))))
fwrite(stats, file.path(out_dir, "sim_significant_effects_stats.csv"))
print(stats[, .(sample_set, dv, panel, n, r2 = round(r2, 3), eta2 = round(eta2, 3), p_value = signif(p_value, 2))])
