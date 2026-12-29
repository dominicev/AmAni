# 8-PlotSignificantEffects.R — Step 5 simulations: accuracy by organism and sampling
#
# Simulated-data counterpart of 6-GroundTruthTesting/scripts/07_plotSignificantEffects.R
# (same panel style): a green (accurate) to red (inaccurate) gradient behind each
# panel with a semi-transparent white grid over it, boxes for categories and a
# linear fit for continuous variables. Only the SURROGATE model's error is shown.
#
# Two versions of the figure, both on the PROPORTIONAL error:
#   abs_prop_error     |surrogate / truth - 1|  (0 = exact, 0.5 = off by half the
#                      species; gradient green at 0)
#   signed_prop_error   surrogate / truth - 1   (negative = underestimate; gradient
#                      green at 0, red at large |error| either way; dashed line at 0)
# Circles = fill_plants FALSE, triangles = TRUE. Point colour: on the absolute error,
# grey = underestimate, white = overestimate; on the signed error, where the axis
# already shows the direction, fill_plants again (white = FALSE, black = TRUE).
# Every panel holds two models, one per fill_plants level, as the extension model
# of 7-PredictiveModel.R: white line = FALSE, black line = TRUE, each with its own
# statistics (utils/fillTrends.R).
#
# ALL effects are plotted, significant or not: every organism and sampling
# independent variable of the PART 1 multivariable model has a panel. The
# model-fit IVs (fill_plants, animal meanlog fitted, delta_meanlog, ratio_sdlog)
# are plotted with the AmAni run settings in 9-PlotParameterEffects.R. Each
# figure has an upper section of two 2 x 2 blocks and a lower row of four:
#   upper  left  = accuracy by ORGANISM: true species richness, true endemism
#                  (mean range size of the truth organism), mean range size of
#                  the sampled species; legend and data note
#          right = accuracy by SAMPLING PARAMETER: cells sampled, share of
#                  species sampled, sampling evenness, spatial clustering
#   lower        = accuracy by SAMPLE COMPLETENESS (measured): records per
#                  cell, Chao2 completeness, mean Chao1 cell completeness, S.D.
#                  of Chao1 cell completeness
# true_cell_comp_mean has no panel: it needs the truth (not observable in real
# data) and PART 1 drops it as collinear with the Chao1 mean.
#
# Two sample sets, each drawn as its own figure (sample_sets in PART 2):
#   main           every simulation test EXCEPT the organism-like samples.
#   organism_like  roach-, beetle- and butterfly-like samples only (10 designs
#                  x 4 replicates per truth), on the same panels. Since
#                  2026-12-23 the designs are also drawn from the richness
#                  truths and the organism endemism truths
#                  (3-SimBioSampleScenarios.R section 3), so two panels show
#                  true richness and true endemism (mean range size of the
#                  truth; one note instead while all samples come from one
#                  truth) and the legend moves below the completeness panels.
#                  Richness and endemism are not fully separated: the
#                  richness truths are more endemic than the baseline truth,
#                  the endemism truths have half its richness.
#                  All their characteristics are measured on these samples and
#                  vary TOGETHER across the designs, so their panels describe
#                  the samples rather than test one factor.
#
# Data (main set): designed characteristics use ONLY the simulation test that was designed to vary that
# characteristic, so the levels are evenly represented (pooling every sample put
# most runs at one value, e.g. 1,581 of 1,721 runs at the baseline 43,156-species
# truth, which drove the fits). Measured characteristics (sampled range size
# and the lower section) are not set by a design: they use every sample of the
# set (main: 121 samples x 2 fill_plants levels).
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
# Every panel is then down-sampled to equal numbers of samples along its x axis
# (utils/balanceSamples.R), so no group of samples dominates a fit:
#   designed factors   the smallest level sets the number per level, with the same
#                      mix of designs in every level (balance_rules below)
#   measured variables five equal-width bins of the x axis, same number per bin;
#                      a bin with fewer samples than that keeps all it has
# The samples kept are the most representative of their group (k-medoids on the
# sample characteristics, never on the error).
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
# reference, but it no longer picks the panels (every IV is plotted): pooled across tests, the design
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
#   sim_significant_effects_balance.csv  samples per group of every panel before
#                                      and after down-sampling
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
source("./5-SensitivityTesting/scripts/utils/balanceSamples.R")
source("./5-SensitivityTesting/scripts/utils/fillTrends.R")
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

#' Truth and true mean range size of each organism-like sample
#'
#' The scenario column is "<truth>-<set>": "Endemism.<level>-roachLike" (an
#' endemism truth: mean range from the endemism summary), "Richness.<level>-..."
#' (a richness truth: mean_obs_per_species of the newest richness summary, the
#' mean range size since the truths hold one row per species x cell) or
#' "blatt-roachLike" etc. (the baseline truth: counted from the truth itself).
#'
#' @param scenario Character vector, the scenario column.
#' @param endem_truth Output of read_endemism_truths().
#' @param truth_dir Folder of the truth datasets and their summaries.
#' @param baseline_file Baseline truth (.RData holding `animal_grid`).
#' @param verbose Logical. Default TRUE.
#' @return data.table: truth_label ("baseline", "Endemism.range6", ...),
#'   truth_mean_range (cells), one row per element of scenario.
org_truth_info <- function(scenario, endem_truth, truth_dir,
                           baseline_file = "./5-SensitivityTesting/data/simFromPlant/animal_grid_data.RData",
                           verbose = TRUE) {
  truth_part   <- sub("-[^-]+$", "", scenario)
  dataset_type <- fifelse(grepl("^Endemism\\.", truth_part), "Endemism",
                          fifelse(grepl("^Richness\\.", truth_part), "Richness", "baseline"))
  level_key <- tolower(gsub("[^A-Za-z0-9]", "", sub("^[^.]+\\.", "", truth_part)))
  mean_range <- rep(NA_real_, length(scenario))
  i_e <- dataset_type == "Endemism"
  mean_range[i_e] <- endem_truth$mean_range_size[match(level_key[i_e], endem_truth$level_key)]
  i_r <- dataset_type == "Richness"
  if (any(i_r)) {
    f <- sort(list.files(truth_dir, pattern = "^richnessSamples\\.summary_.*\\.csv$", full.names = TRUE))
    rt <- fread(f[length(f)])
    if (verbose) message("  richness truths: ", basename(f[length(f)]))
    mean_range[i_r] <- rt$mean_obs_per_species[match(level_key[i_r], tolower(gsub("[^A-Za-z0-9]", "", rt$scenario)))]
  }
  i_b <- dataset_type == "baseline"
  if (any(i_b)) {
    base_env <- new.env()
    load(baseline_file, envir = base_env)
    base_cells <- unique(data.table(species = base_env$animal_grid$scientificName,
                                    grid_id = base_env$animal_grid$grid_id))
    mean_range[i_b] <- nrow(base_cells) / uniqueN(base_cells$species)
    if (verbose) message("  baseline truth: mean range ", round(mean_range[which(i_b)[1]], 2), " cells")
  }
  if (anyNA(mean_range)) stop("No mean range size for truth(s): ",
                              paste(unique(truth_part[is.na(mean_range)]), collapse = ", "))
  data.table(truth_label = fifelse(i_b, "baseline", truth_part), truth_mean_range = mean_range)
}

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
# Roach-, beetle- and butterfly-like samples: 10 designs x 4 replicates on the
# baseline truth and, since 2026-12-23, on the richness truths
# (3-SimBioSampleScenarios.R section 3). True richness gets a panel when the
# samples span more than one truth. Cells, share of species, evenness and
# clustering vary TOGETHER across the 10 designs, so these panels describe the
# samples rather than test one factor.
d_o <- merge(a[organism_group %in% org_groups],
             spacing[, .(input_file, n_cells_sampled = n_cells, spacing_ratio)], by = "input_file")
d_o <- pair_samples(d_o[, x := input_file])                  # x set per panel below
o_cells <- copy(d_o)[, x := log10(n_cells_sampled)]
o_share <- copy(d_o)[, x := prop_species]
o_even  <- copy(d_o)[, x := as.numeric(sampling_evenness)]
o_clust <- copy(d_o)[, x := spacing_ratio]
d_o[, c("truth_label", "truth_mean_range") := org_truth_info(scenario, endem_truth, truth_dir)]
o_rich  <- copy(d_o)[, x := log10(truth_species)]
o_endem <- copy(d_o)[, x := log10(truth_mean_range)]
o_truth <- sort(unique(d_o$truth_species))
o_range <- sort(unique(round(d_o$truth_mean_range, 2)))
o_n_truths <- uniqueN(d_o$truth_label)
message("Organism-like samples: ", uniqueN(d_o$input_file), " samples from ", o_n_truths,
        " truth(s); richness ", paste(format(o_truth, big.mark = ","), collapse = ", "),
        " species; mean range ", paste(o_range, collapse = ", "), " cells")

# ── Measured characteristics (every IV of the PART 1 model gets a panel) ───────
# These are not set by a simulation design: they are measured on each sample.
# The model-fit IVs (fill_plants, animal meanlog fitted, delta_meanlog,
# ratio_sdlog) are plotted with the run settings in 9-PlotParameterEffects.R. Each uses every baseline-setting sample of its set run at
# both fill_plants levels (main: all tests but the organism-like samples).
# true_cell_comp_mean is left out: it needs the truth (not observable) and
# PART 1 drops it as collinear with the Chao1 mean.
d_m <- a[!organism_group %in% org_groups][, x := input_file]
d_m <- pair_samples(d_m)                                     # x set per panel below

#' Panel data of the measured characteristics of one sample set
#'
#' @param dd Paired baseline rows of the set (one row per sample x fill_plants).
#' @return Named list of data.tables, each with x set.
measured_data <- function(dd) {
  setx <- function(expr) { out <- copy(dd); out[, x := eval(expr, out)]; out }
  list(sampled_range    = setx(quote(log10(sample_mean_range_size))),
       records_per_cell = setx(quote(log10(total_observations / exp(n_grid_cells)))),
       chao2            = setx(quote(chao2_completeness)),
       chao1_mean       = setx(quote(comp_mean)),
       chao1_sd         = setx(quote(comp_sd)))
}

#' Panel specs of the measured characteristics
#'
#' @param md Output of measured_data().
#' @return Named list of panel specs (as panel_specs entries).
measured_specs <- function(md) {
  rng_br <- c(1, 2, 3, 5, 10, 20)
  rpc_br <- c(1, 3, 10, 30, 100, 300, 1000)
  list(
    sampled_range    = list(dd = md$sampled_range, type = "num", title = "Range Size of\nSampled Species",
                            xlab = "Mean range size, sampled species (cells, log)",
                            x_breaks = log10(rng_br), x_labels = as.character(rng_br)),
    records_per_cell = list(dd = md$records_per_cell, type = "num", title = "Records\nper Cell",
                            xlab = "Records per sampled cell (log scale)",
                            x_breaks = log10(rpc_br), x_labels = format(rpc_br, big.mark = ",", trim = TRUE)),
    chao2            = list(dd = md$chao2, type = "num", title = "Chao2\nCompleteness",
                            xlab = "Observed / Chao2 species"),
    chao1_mean       = list(dd = md$chao1_mean, type = "num", title = "Mean Chao1\nCell Completeness",
                            xlab = "Mean Chao1 cell completeness"),
    chao1_sd         = list(dd = md$chao1_sd, type = "num", title = "Chao1 Completeness\nVariation",
                            xlab = "S.D. of Chao1 cell completeness"))
}
meas_main <- measured_specs(measured_data(d_m))
meas_org  <- measured_specs(measured_data(d_o))

# ── Panel specs per sample set ──────────────────────────────────────────────────
specs_main <- list(
  true_richness = list(dd = d_rich, type = "num", title = "True Species\nRichness", subtitle = "(Rich)",
                       xlab = "True species richness (log scale)",
                       x_breaks = 2:6, x_labels = c("100", "1K", "10K", "100K", "1M")),
  true_endemism = list(dd = d_endem, type = "num", title = "True Endemism\n(Mean Range Size)", subtitle = "(End)",
                       xlab = "True mean range size (cells)"),
  n_cells       = list(dd = d_cells, type = "num", title = "Number of\nCells Sampled", subtitle = "(S.Cell.Number)",
                       xlab = "Cells sampled (log scale)",
                       x_breaks = log10(c(5, 10, 20, 40)), x_labels = c("5", "10", "20", "40")),
  share_species = list(dd = d_share, type = "num", title = "Share of Species\nSampled", subtitle = "(S.Sp.Completeness)",
                       xlab = "Species sampled / true species"),
  evenness      = list(dd = d_even, type = "num", title = "Sampling\nEvenness", subtitle = "(S.Sp.Evenness)",
                       xlab = "Evenness of records (1 = even)"),
  clustering    = list(dd = d_clust, type = "num", title = "Spatial\nClustering", subtitle = "(S.Cell.Clustering)",
                       xlab = "Cell spacing / random (1 = random)", x_ref = 1))
specs_main <- c(specs_main, meas_main)
# True richness and true endemism of the organism-like samples: one panel each
# once they span several truths, one note while they all come from one truth
# (the richness slot keeps its name, true_rich_endem, in the layout below)
org_truth_varied <- o_n_truths > 1
org_rich_spec <- if (length(o_truth) > 1) {
  list(dd = o_rich, type = "num", title = "True Species\nRichness", subtitle = "(Rich)",
       xlab = "True species richness (log scale)",
       x_breaks = 2:6, x_labels = c("100", "1K", "10K", "100K", "1M"))
} else if (org_truth_varied) {
  list(type = "note", title = "True Species\nRichness",
       text = paste0("Not varied:\n", format(o_truth, big.mark = ","), " species\nin every truth"))
} else {
  list(type = "note", title = "True Richness\n& Endemism",
       text = paste0("Not varied:\nevery organism-like sample\nwas drawn from the\nbaseline truth (",
                     format(o_truth, big.mark = ","), " species)"))
}
org_endem_spec <- if (length(o_range) > 1) {
  rng_br <- c(5, 10, 20, 30)
  list(dd = o_endem, type = "num", title = "True Endemism\n(Mean Range Size)", subtitle = "(End)",
       xlab = "True mean range size (cells, log scale)",
       x_breaks = log10(rng_br), x_labels = as.character(rng_br))
} else {
  list(type = "note", title = "True Endemism\n(Mean Range Size)",
       text = paste0("Not varied:\n", o_range, " cells\nin every truth"))
}
specs_org <- c(list(
  true_rich_endem = org_rich_spec,
  organism_like = list(dd = d_org, type = "cat", title = "Organism-like\nSamples",
                       subtitle = "(S.Cockroach, S.Beetle, S.Butterfly)",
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
                       xlab = "Cell spacing / random (1 = random)", x_ref = 1)), meas_org)
if (org_truth_varied) specs_org$true_endem_org <- org_endem_spec

# ── Equal numbers of samples along the x axis of every panel ────────────────────
# Sample characteristics that decide which samples represent a group (no error or
# model output among them)
balance_features <- c("n_grid_cells", "trueSpeciesRichness", "prop_species", "evenness_num", "log_records",
                      "log_range", "chao2_completeness", "comp_mean", "comp_sd")
#' Columns used by the balancing: numeric features and design strata
#' @param specs Named list of panel specs.
#' @return specs with the columns added to every dd.
add_balance_cols <- function(specs) {
  lapply(specs, function(sp) {
    if (is.null(sp$dd)) return(sp)
    sp$dd <- copy(sp$dd)[, `:=`(evenness_num = as.numeric(sampling_evenness), log_records = log(total_observations),
                                log_range = log(sample_mean_range_size),
                                truth_part = fifelse(grepl("^(Endemism|Richness)\\.", scenario),
                                                     sub("-[^-]+$", "", scenario), "baseline"),
                                org_design = paste(organism_group, round(exp(n_grid_cells) / 100), prop_species, sampling_evenness))]
    sp
  })
}
# Panels not listed: measured variables, binned
balance_rules <- list(
  main = list(true_richness = list(by = "level"), true_endemism = list(by = "level"),
              n_cells = list(by = "level", strata = "profile"),
              share_species = list(by = "level", strata = "n_sites_design"),
              evenness = list(by = "level")),
  organism_like = list(true_rich_endem = list(by = "level", strata = "org_design"),
                       true_endem_org = list(by = "level", strata = "org_design"),
                       organism_like = list(by = "level", strata = "truth_part"),
                       n_cells = list(by = "level", strata = "truth_part"),
                       share_species = list(by = "level", strata = "truth_part"),
                       evenness = list(by = "level", strata = "truth_part")))
message("Balancing, main set (samples per group):")
specs_main <- balance_specs(add_balance_cols(specs_main), balance_rules$main, "input_file", balance_features)
message("Balancing, organism-like set:")
specs_org  <- balance_specs(add_balance_cols(specs_org), balance_rules$organism_like, "input_file", balance_features)
fwrite(rbind(cbind(sample_set = "main", balance_table(specs_main)),
             cbind(sample_set = "organism_like", balance_table(specs_org))),
       file.path(out_dir, "sim_significant_effects_balance.csv"))

# Each figure = sections of rows of 4 slots. A section has a left and a right
# block (read row by row) with a header per block (head_left / head_right) or
# one header across the row (head). "legend_note" is the legend plus the data
# note.
note_main <- paste0("Designed characteristics use only the\n",
                    "simulation test that varied them; measured\n",
                    "ones (range size of sampled species and\n",
                    "the lower section) use all tests. Down-sampled\n",
                    "to equal numbers along each x axis. Baseline\n",
                    "settings, both fill_plants levels on the\n",
                    "same samples. Organism-like samples\n",
                    "are excluded (own figure). Clustering:\n",
                    "measured ", clust_note)
note_org <- paste0("Organism-like samples only (10 designs\n",
                   "x 4 replicates",
                   if (org_truth_varied) paste0(" on ", o_n_truths, " truths") else "",
                   "),\ndown-sampled to equal numbers along each\n",
                   "x axis. Baseline settings, both\nfill_plants levels. Their\n",
                   "characteristics vary together across\n",
                   "the designs, so the panels are not\n",
                   "independent tests.")
bottom_section <- list(head = "Accuracy by sample completeness (measured)",
                       left = c("records_per_cell", "chao2"), right = c("chao1_mean", "chao1_sd"))
top_right <- c("n_cells", "share_species", "evenness", "clustering")
sample_sets <- list(
  main = list(specs = specs_main, file_tag = "", note = note_main, sections = list(
    list(head_left = "Accuracy by organism",
         left = c("true_richness", "true_endemism", "sampled_range", "legend_note"),
         head_right = "Accuracy by sampling parameter", right = top_right),
    bottom_section)),
  organism_like = list(specs = specs_org, file_tag = "organism_like_", note = note_org, sections = if (org_truth_varied) {
    # Several truths: true richness AND true endemism panels; the legend and
    # note move to a second row below the completeness panels ("blank" = empty)
    list(list(head_left = "Organism-like samples: accuracy by organism",
              left = c("organism_like", "sampled_range", "true_rich_endem", "true_endem_org"),
              head_right = "Accuracy by sampling parameter", right = top_right),
         list(head = bottom_section$head,
              left  = c(bottom_section$left, "legend_note", "blank"),
              right = c(bottom_section$right, "blank", "blank")))
  } else {
    list(list(head_left = "Organism-like samples: accuracy by organism",
              left = c("organism_like", "sampled_range", "true_rich_endem", "legend_note"),
              head_right = "Accuracy by sampling parameter", right = top_right),
         bottom_section)
  }))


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
# Points, trend lines and statistics per fill_plants level: utils/fillTrends.R
panel_theme <- theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14, lineheight = 0.9),
        plot.subtitle = element_text(hjust = 0.5, size = 11, colour = "grey25"),   # treatment name
        axis.title.x = element_text(size = 12), axis.title.y = element_blank(),
        axis.text = element_text(size = 8, colour = "grey40"),
        panel.grid = element_blank(),            # replaced by grid_layers() over the gradient
        legend.position = "none")

#' Treatment name shown under a panel title
#'
#' Panels of a designed simulation treatment carry its manuscript name
#' (e.g. "(S.Cell.Number)"); measured characteristics and the organism-like
#' figure's sampling panels have none and get a blank line, so every panel
#' keeps the same title height and the panels stay aligned.
#'
#' @param spec One panel spec (optional field subtitle).
#' @return Character subtitle.
panel_subtitle <- function(spec) if (is.null(spec$subtitle)) " " else spec$subtitle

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
      labs(title = spec$title, subtitle = panel_subtitle(spec), x = " ") + panel_theme + theme(axis.text = element_blank())
    return(list(plot = p, stats = NULL))
  }
  dd <- copy(spec$dd)[!is.na(x) & !is.na(get(ctx$y_col))]
  dd[, y := as.numeric(get(ctx$y_col))]
  y_br <- inner_breaks(ctx$y_lim)
  pf   <- point_fill(ctx$signed)
  base <- c(list(bg_layer(ctx$y_lim, ctx$signed)))
  dd[, y_plot := y]
  if (spec$type == "num") {
    x_rng <- range(c(dd$x, spec$x_ref))                       # keep the reference line in view
    x_lim <- x_rng + c(-1, 1) * 0.05 * diff(x_rng)
    x_br  <- if (is.null(spec$x_breaks)) inner_breaks(x_lim) else spec$x_breaks
    x_lb  <- if (is.null(spec$x_labels)) waiver() else spec$x_labels
    tr <- trend_layers(dd)
    p <- ggplot(dd, aes(x, y)) + base + grid_layers(y_br, x_br)
    if (ctx$signed) p <- p + geom_hline(yintercept = 0, linetype = "dashed", colour = "grey20", linewidth = 0.5)
    # Optional x reference (e.g. spacing ratio 1 = random cell placement)
    if (!is.null(spec$x_ref)) p <- p + geom_vline(xintercept = spec$x_ref, linetype = "dashed",
                                                  colour = "grey20", linewidth = 0.5)
    p <- p +
      tr$band + geom_point(aes(fill = .data[[pf$var]], shape = fp_run, colour = fp_run), size = 1.8, stroke = 0.4,
                           alpha = 0.85) + tr$line +
      scale_x_continuous(breaks = x_br, labels = x_lb) +
      coord_cartesian(xlim = x_lim, ylim = ctx$y_lim, expand = FALSE)
  } else {
    dd <- dd[, x := droplevels(x)]
    p <- ggplot(dd, aes(x, y)) + base + grid_layers(y_br)
    if (ctx$signed) p <- p + geom_hline(yintercept = 0, linetype = "dashed", colour = "grey20", linewidth = 0.5)
    p <- p +
      box_layers(dd, pf) +
      scale_x_continuous(breaks = seq_len(nlevels(dd$x)), labels = levels(dd$x)) +
      coord_cartesian(xlim = c(0.4, nlevels(dd$x) + 0.6), ylim = ctx$y_lim, expand = FALSE)
  }
  fs <- fill_stats(dd, spec$type, ctx$dv, key)
  p <- p + annotate("label", x = -Inf, y = Inf, hjust = 0, vjust = 1, size = 2.4, label.size = 0,
                    fill = adjustcolor("white", 0.6), label = fs$label, lineheight = 1) +
    pf$scales + fp_shape + scale_y_continuous(breaks = y_br) +
    labs(title = spec$title, subtitle = panel_subtitle(spec), x = spec$xlab) + panel_theme
  list(plot = p, stats = fs$stats)
}

#' Build, draw and save one version of the figure for one sample set
#'
#' Layout: one section per entry of the set's `sections`, each a header row
#' and two rows of four panel slots: a left and a right 2 x 2 block (slot names
#' are panel keys or "legend_note"), separated by a grey line.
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
    c(min(y_all, na.rm = TRUE) - 0.04 * span, max(y_all, na.rm = TRUE) + 0.2 * span)
  } else c(0, max(y_all, na.rm = TRUE) * 1.2)
  ctx <- list(dv = dv_name, y_col = dv_spec$col, y_lim = y_lim, signed = dv_spec$signed)
  panels <- lapply(setNames(keys, keys), function(k) make_panel(set$specs[[k]], k, ctx))
  g <- lapply(panels, function(pn) ggplotGrob(pn$plot))

  # Legend and data note for the free slot(s) of the organism block
  leg_plot <- fill_legend_plot(dv_spec$signed) +
    theme_void() + theme(legend.position = "bottom", legend.direction = "vertical", legend.box = "vertical",
                         legend.key.width = unit(1.3, "cm"), legend.text = element_text(face = "bold", size = 12))
  leg_gt <- ggplotGrob(leg_plot)                               # the guide grob itself, so it centres in its slot
  leg_i  <- which(grepl("guide-box", leg_gt$layout$name) &
                    !vapply(leg_gt$grobs, inherits, logical(1), "zeroGrob"))[1]
  g$legend <- leg_gt$grobs[[leg_i]]
  g$note   <- textGrob(set$note, gp = gpar(fontsize = 10, col = "grey30", lineheight = 1.05))
  g$legend_note <- arrangeGrob(g$legend, g$note, ncol = 1, heights = unit(c(1.2, 1), "null"))
  g$blank       <- nullGrob()                                 # empty slot

  ylab <- textGrob(dv_spec$ylab, rot = 90, gp = gpar(fontsize = 15, lineheight = 0.95))
  sep  <- linesGrob(x = unit(c(0.5, 0.5), "npc"), y = unit(c(0.03, 0.97), "npc"),
                    gp = gpar(col = "grey60", lwd = 1.2))
  widths <- unit.c(unit(1.3, "cm"), unit(c(1, 1), "null"), unit(0.7, "cm"), unit(c(1, 1), "null"))
  # One row of four slots; the grey separator only between two headed blocks
  make_row <- function(left2, right2, split = TRUE) {
    arrangeGrob(grobs = c(list(ylab), g[left2], list(if (split) sep else nullGrob()), g[right2]),
                nrow = 1, widths = widths)
  }
  head_gp <- gpar(fontsize = 17, fontface = "bold", col = "grey20")
  # Header: one title per block (head_left / head_right) or one across the row (head)
  make_header <- function(sec) {
    if (!is.null(sec$head)) {
      return(arrangeGrob(nullGrob(), textGrob(sec$head, gp = head_gp), nrow = 1,
                         widths = unit.c(unit(1.3, "cm"), unit(1, "null"))))
    }
    arrangeGrob(grobs = list(nullGrob(), textGrob(sec$head_left, gp = head_gp), nullGrob(),
                             textGrob(sec$head_right, gp = head_gp)),
                nrow = 1, widths = unit.c(unit(1.3, "cm"), unit(2, "null"), unit(0.7, "cm"), unit(2, "null")))
  }
  # Each section: header, then one row per pair of slots of each block
  sec_rows <- vapply(set$sections, function(sec) length(sec$left) / 2, numeric(1))
  rows <- unlist(lapply(set$sections, function(sec) {
    c(list(make_header(sec)),
      lapply(seq_len(length(sec$left) / 2), function(r) {
        k <- (2 * r - 1):(2 * r)
        make_row(sec$left[k], sec$right[k], split = is.null(sec$head))
      }))
  }), recursive = FALSE)
  fig <- arrangeGrob(grobs = rows, ncol = 1,
                     heights = do.call(unit.c, lapply(sec_rows, function(n_r)
                       unit.c(unit(0.9, "cm"), unit(rep(4.4, n_r), "null")))))

  w <- (1.3 + 0.7) / 2.54 + 4 * 3.8; h <- sum(0.9 / 2.54 + 4.4 * sec_rows)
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
print(stats[, .(sample_set, dv, panel, fill_plants, n, r2 = round(r2, 3), eta2 = round(eta2, 3), p_value = signif(p_value, 2))])
