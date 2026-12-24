# =============================================================================
# 7-PredictiveModel.R
# -----------------------------------------------------------------------------
# PURPOSE
#   Build a single multivariate linear model that predicts the *proportional*
#   number of species missing from a species-richness estimate, given observable
#   sampling characteristics.  The fitted model produces a practical prediction
#   equation that can be applied to real occurrence datasets without knowing the true community.
#
#   Phase 1: fit a parsimonious 3-variable model — easy to visualise in 3D
#             and interpret for a biological audience.
#   Phase 2: expand to all variables that significantly improve fit in combination.
#
# INPUTS  (exported by Scripts 5 & 6)
#   results/p_df_analysis.csv          — full analysis dataset (all IVs + DVs)
#   results/p_vi_magn.csv              — variable importance (magnitude bias)
#   results/p_vi_prop.csv              — variable importance (proportional bias)
#   results/p_sig_counts.csv           — # experiments each IV is significant in
#   results/p_lm_all.csv               — per-experiment LM table
#   results/p_interaction_summary.csv  — significant interactions from Notebook 6
#
# OUTPUTS
#   results/p_model_3var.rds             — fitted 3-variable model object
#   results/p_model_final.rds            — fitted final (extended) model object
#   results/p_model_log_ratio.rds        — the same models as used on real data (SamplingExtensionModel.R)
#   results/p_model_coefficients.csv     — coefficient table (original + scaled units)
#   results/p_model_scale_params.csv     — centering/scaling parameters per predictor
#   results/p_df_analysis_predictions.csv — training data + model predictions + residuals
#   results/p_model_lodo_cv_summary.csv   — leave-one-design-out CV: error per model (Section 3e)
#   results/p_model_lodo_cv_predictions.csv — held-out predictions, one row per dataset x model
#   results/p_model_lodo_cv_terms.csv     — how often stepAIC kept each predictor across folds
#   results/p_model_lodo_cv_response_comparison.csv — signed error vs log ratio as response (Section 3f)
#   results/p_model_plots/               — diagnostic and visualisation plots
#
# FLOW
#   1. Setup & load
#   2. Variable selection (candidate pool + collinearity check)
#   3. Simple 3-variable model + diagnostics + 3D visualisation
#   4. Extended model (all significant predictors + key interactions)
#   5. Prediction function and worked examples
#   6. Model export
#   7. Notes and caveats
# =============================================================================


# SETUP ----
{
  library(knitr)
  library(rstudioapi)

  if (exists(".amani_wd")) {
    setwd(.amani_wd)
  } else {
    script_dir <- dirname(rstudioapi::getActiveDocumentContext()$path)
    parent_dir <- file.path(script_dir, "../..")
    knitr::opts_knit$set(root.dir = parent_dir)
    setwd(parent_dir)
  }

  # Packages
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(car)      # Type III ANOVA + VIF
  # library(plotly) or library(rgl)  — for 3D visualisation in Section 3c
  # library(MASS)    — for stepAIC in Section 4b
  # library(MuMIn)   — optional: dredge() for all-subsets selection

  # Paths
  results_folder <- "./5-SensitivityTesting/results/"
  model_plot_dir <- file.path(results_folder, "p_model_plots")
  dir.create(model_plot_dir, showWarnings = FALSE, recursive = TRUE)

  # Load exports
  df_analysis   <- fread(file.path(results_folder, "p_df_analysis.csv"))
  vi_prop       <- read.csv(file.path(results_folder, "p_vi_prop.csv"))
  lm_all        <- read.csv(file.path(results_folder, "p_lm_all.csv"))
  int_summary   <- read.csv(file.path(results_folder, "p_interaction_summary.csv"))
  # int_summary is output of Notebook 6; load after running that script.

  # Two-version analysis: fit all models separately for fill_plants = TRUE / FALSE.
  # The 84 floor-experiment rows where fill_plants is NA are dropped in both subsets.
  # NOTE: vi_prop was computed on pooled data; it is used only for predictor RANKING
  # (Section 2a) and is therefore acceptable as a common reference for both subsets.
  fp_levels <- c("FALSE", "TRUE")

  # --- One row per sample dataset --------------------------------------------
  # Every sample dataset is run under several parameter settings, and its
  # sampling predictors (comp_*, prop_species, n_grid_cells,
  # sample_mean_range_size) are identical across those runs. Fitting on all of
  # them treats one dataset as several independent rows. The models are therefore
  # fitted on ONE setting per fill_plants level, so each dataset contributes one
  # row to each model. Defaults = the combination used in production
  # (AmAni.run.R); change them if the settings comparison in Scripts 5-6 points to
  # a different combination. The unfiltered table is kept as df_analysis_all.
  model_settings <- list(
    fill_animals              = "FALSE",
    filter_plant_completeness = "none",
    fit_params                = "amplitude, meanlog, sdlog"
  )
  df_analysis_all <- df_analysis
  keep_setting <- rep(TRUE, nrow(df_analysis))
  for (setting_name in names(model_settings)) {
    keep_setting <- keep_setting &
      as.character(df_analysis[[setting_name]]) %in% model_settings[[setting_name]]
  }
  # Completeness-floor runs remove cells before modelling: a separate experiment.
  if ("completeness_floor" %in% names(df_analysis)) {
    keep_setting <- keep_setting & is.na(df_analysis$completeness_floor)
  }
  df_analysis <- df_analysis[keep_setting, ]
  rows_per_dataset <- table(df_analysis$input_file, as.character(df_analysis$fill_plants))
  if (nrow(df_analysis) == 0) {
    stop("No rows match model_settings; check the values against df_analysis_all.")
  }
  if (any(rows_per_dataset > 1)) {
    stop("Some sample datasets still contribute more than one row per fill_plants ",
         "level under model_settings: ",
         paste(rownames(rows_per_dataset)[rowSums(rows_per_dataset > 1) > 0], collapse = ", "))
  }
  message("Model rows (one per sample dataset): ",
          paste0("fill_plants = ", colnames(rows_per_dataset), ": ",
                 colSums(rows_per_dataset), collapse = "; "),
          "  [", nrow(df_analysis_all), " rows in the full table; settings: ",
          paste(names(model_settings), unlist(model_settings), sep = " = ", collapse = ", "), "]")

  # Primary DV for the predictive model
  # abs_prop_error: unsigned proportional error — tells "how wrong" the estimate is
  # bias_prop: signed proportional bias — tells "which direction and how far"
  # signed_prop_error = (best_estimate - true) / true  (= bias_prop - 1):
  #   negative -> the surrogate underestimates, positive -> it overestimates.
  # log_ratio_error = log(best_estimate / true)  (= log(bias_prop)):
  #   same sign convention; -0.69 = half the true richness, +0.69 = double.
  # Decision (2026-12-24): log_ratio_error is the prediction target. The model is
  # applied downstream to CORRECT the surrogate estimate,
  #   fullGamma = partialGamma / exp(log_ratio_error)
  # (Section 4e and 2-ModellingAnimals/scripts/utils/SamplingExtensionModel.R).
  # From 2026-12-16 until then the target was signed_prop_error, with
  # fullGamma = partialGamma / (1 + signed_prop_error): that explodes as the
  # predicted error nears -1 (Mantodea: 237 -> 23,200 species) and has no solution
  # below it. exp() is always positive, so every prediction gives an estimate.
  # Predicted errors are reported as proportions, expm1(log_ratio_error).
  df_analysis$signed_prop_error <- df_analysis$bias_prop - 1
  if (any(df_analysis$bias_prop <= 0, na.rm = TRUE)) stop("Estimates of zero species have no log ratio.")
  df_analysis$log_ratio_error   <- log(df_analysis$bias_prop)
  primary_dv <- "log_ratio_error"
  message("Primary DV: ", primary_dv, "  (range ",
          paste(round(range(df_analysis[[primary_dv]], na.rm = TRUE), 3), collapse = " to "),
          ")")
}


# =============================================================================
# SECTION 1: VARIABLE SELECTION ----


## 1a. Candidate predictor pool ----
# NOTE on ranking: the outline proposed scoring candidates by
#   partial_eta_sq (vi_prop) x N_Sig_Experiments (sig_counts).
# In practice sig_counts is degenerate here — Script 5 fit most per-experiment
# models with a single FOCAL IV each, so only `sampling_evenness` ever lands in
# sig_counts. We therefore rank candidates by vi_prop partial eta-squared alone
# (computed on bias_prop = signed_prop_error + 1, i.e. on the DV's own scale).
{
  # --- Exclusion sets -------------------------------------------------------
  # Simulation-only: require the TRUE community, unknowable for real datasets.
  sim_only <- c("trueSpeciesRichness", "n_species", "cellsPerSpp", "SppPerStartCell",
                # Not offered to the model. comp_*_true: truth-based completeness, kept
                # for diagnostics when comp_* is Chao1-based. prop_species_total (the
                # truth Chao2 estimates) and the Chao2 inputs are diagnostics; remove one from
                # this list to offer it to the model (the application code in
                # SamplingExtensionModel.R would then have to supply it too).
                "comp_mean_true", "comp_sd_true", "comp_spread_true",
                "prop_species_total", "comp_median_true",
                # Superseded as model predictors (2026-12-17): prop_species is a
                # sampler setting with no counterpart in real data, replaced by
                # chao2_completeness; comp_mean is replaced by comp_median.
                "prop_species", "comp_mean",
                "chao2_S_obs", "chao2_Q1", "chao2_Q2")

  # Entirely-NA placeholder columns (unused legacy range-size fields).
  allNA <- names(df_analysis)[sapply(df_analysis, function(x) all(is.na(x)))]

  # Populated only in the completeness-floor experiment (~80% NA when pooled);
  # keeping them would collapse the complete-case sample. Revisit in a
  # floor-specific model if needed.
  floor_only <- c("completeness_floor", "n_cells_filtered", "completeness_floor_min_records",
                  "n_grid_cells_before", "n_grid_cells_after", "min_completeness")

  # Metadata, identifiers, DVs/DV-derived, constants, and categoricals reserved
  # for Phase 2 (this Phase-1 pool is numeric only).
  non_ivs <- c("input_file", "fit_params", "scenario", "test", "best_estimate",
               "lower_bound", "upper_bound", "param_names_fit",
               "delta_meanlog_status", "estimate_direction", "organism_group",
               "prop_sites", "sampling_fraction",
               "bias_magn", "bias_prop", "abs_error", "abs_prop_error",
               "signed_prop_error", "log_ratio_error",
               "fill_plants", "fill_animals", "filter_plant_completeness",
               "fill_interaction", "clustering_label",
               "sample_endemism_min", "sample_endemism_max")

  numeric_cols  <- names(df_analysis)[sapply(df_analysis, is.numeric)]
  candidate_ivs <- setdiff(numeric_cols,
                           unique(c(sim_only, allNA, floor_only, non_ivs)))

  # --- Annotate each candidate ---------------------------------------------
  # source: main_effect for all Phase-1 candidates (interactions added in 3a).
  # availability: whether the IV is directly OBSERVABLE from occurrence records
  #   or a PROXY that must be ESTIMATED for real data.
  #   • comp_mean/comp_sd/comp_spread and prop_species are computed here from the
  #     known simulated community. For a real dataset they are NOT directly
  #     observed and would need estimation (e.g. Chao-style completeness,
  #     estimated species pool). Flagged as "proxy (estimable)".
  #   UPDATE 2026-12-16: comp_* are supplied by Script 5 in ESTIMATED form (per-cell
  #   Chao1 completeness, computed with the animal model's own functions) when the
  #   sample carries n_records (abundance-based sampling); see the
  #   completeness_source column. prop_species remains the KNOWN value from the
  #   sampler; on real data the animal model puts Chao2 completeness in its place.
  #   UPDATE 2026-12-17: the regional predictor is now chao2_completeness and the
  #   per-cell location predictor comp_median, both computed with the same
  #   functions the animal model uses on real data.
  proxy_ivs <- c("comp_median", "comp_sd", "comp_spread", "chao2_completeness")
  candidate_meta <- data.frame(
    iv           = candidate_ivs,
    source       = "main_effect",
    data_type    = "continuous",
    n_complete   = sapply(candidate_ivs, function(v) sum(!is.na(df_analysis[[v]]))),
    vi_prop_eta  = vi_prop$Partial_Eta_Sq[match(candidate_ivs, vi_prop$IV)],
    availability = ifelse(candidate_ivs %in% proxy_ivs,
                          "proxy (estimable)", "observable"),
    stringsAsFactors = FALSE
  )
  candidate_meta <- candidate_meta[order(-candidate_meta$vi_prop_eta), ]
  rownames(candidate_meta) <- NULL
  message("Candidate pool (", length(candidate_ivs), " numeric IVs):")
  print(candidate_meta)
}

## 1b. Collinearity check ----
# Pairwise correlations on the candidate pool; flag |r| > 0.80 and keep one
# representative per collinear cluster. Representative chosen for interpretability
# / availability and, where tied, higher vi_prop importance.
{
  cor_ivs <- candidate_meta$iv
  cormat  <- cor(as.matrix(df_analysis[, ..cor_ivs]), use = "pairwise.complete.obs")

  # Heatmap of the correlation matrix.
  cor_long <- as.data.frame(as.table(cormat))
  names(cor_long) <- c("v1", "v2", "r")
  print(
    ggplot(cor_long, aes(v1, v2, fill = r)) +
      geom_tile(color = "grey90") +
      geom_text(aes(label = round(r, 2)), size = 2.6) +
      scale_fill_gradient2(limits = c(-1, 1), low = "#b2182b",
                           mid = "white", high = "#2166ac") +
      labs(x = NULL, y = NULL,
           title = "Candidate IV correlation matrix",
           subtitle = "Clusters with |r| > 0.80 collapsed to one representative") +
      theme_minimal(base_size = 10) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  )

  hi <- which(abs(cormat) > 0.80 & upper.tri(cormat), arr.ind = TRUE)
  flagged <- data.frame(v1 = rownames(cormat)[hi[, 1]],
                        v2 = colnames(cormat)[hi[, 2]],
                        r  = round(cormat[hi], 2))
  message("Collinear pairs (|r| > 0.80):")
  print(flagged)

  # --- Resolution decisions (documented) ------------------------------------
  # Range-size cluster: mean/sd/median range size are r 0.73-0.97.
  #   Keep sample_mean_range_size (most interpretable proxy for endemism).
  # Sampling-extent cluster: n_grid_cells / total_observations /
  #   sample_numberStartSites / sample_diffusion are r 0.80-0.95.
  #   Keep n_grid_cells (clearest "number of sampled sites"; fully observed;
  #   central to the filtering steps).
  # Evenness/spread cluster: sampling_evenness ~ comp_spread = -0.91.
  #   Keep comp_spread (higher vi_prop importance; part of the completeness set).
  collinear_drops <- c("sample_sd_range_size", "sample_median_range_size",
                       "total_observations", "sample_numberStartSites",
                       "sample_diffusion", "sampling_evenness")

  final_candidates <- setdiff(candidate_meta$iv, collinear_drops)

  # Confirm the survivors are mutually below threshold.
  cm_final <- cor(as.matrix(df_analysis[, ..final_candidates]),
                  use = "pairwise.complete.obs")
  message("Final candidates (", length(final_candidates), "): ",
          paste(final_candidates, collapse = ", "))
  message("Max |r| among final candidates: ",
          round(max(abs(cm_final[upper.tri(cm_final)])), 2),
          "  (VIF re-checked after fitting in Section 2c).")
}


# =============================================================================
# SECTION 2: SIMPLE 3-VARIABLE MODEL ----

# Select the 3 predictors with the largest consistent effect (highest partial
# eta-sq in vi_prop AND significant in the most experiments in sig_counts) that
# are also available from real occurrence records.
# 3 variables → easy 3D surface plot and a clean introductory result.


## 2a. Select the 3 predictors ----
# Rank final_candidates by vi_prop partial eta-squared (pooled-data proxy for
# signed_prop_error importance). The same top-3 set is used as a starting point
# for both fill_plants subsets; within-subset importance is re-examined in 2b.
{
  rank_df <- candidate_meta[candidate_meta$iv %in% final_candidates,
                             c("iv", "vi_prop_eta", "availability")]
  rank_df <- rank_df[order(-rank_df$vi_prop_eta), ]
  rownames(rank_df) <- NULL

  message("Candidates ranked by vi_prop partial eta-squared:")
  print(rank_df)

  # Top 3 predictors
  IV1 <- rank_df$iv[1]   # comp_spread  — completeness heterogeneity
  IV2 <- rank_df$iv[2]   # comp_mean    — mean site-level completeness
  IV3 <- rank_df$iv[3]   # prop_species — community representation breadth
  message("\nSelected: IV1 = ", IV1, ", IV2 = ", IV2, ", IV3 = ", IV3)
}


## 2b. Fit the 3-variable model (both fill_plants levels) ----
# All IVs are continuous and fully observed (n = 404 minus floor-experiment NAs).
# Models fitted separately for fill_plants = FALSE and TRUE.
# Centering/scaling is done within each subset (separate scale_params).
{
  model_3var      <- list()   # fitted lm objects, keyed by fill_plants level
  scale_params_3var <- list() # per-predictor mean + sd used in scaling
  df_3var         <- list()   # complete-case modelling data per level

  for (fp in fp_levels) {
    sub <- as.data.frame(df_analysis[df_analysis$fill_plants == fp, ])
    sub <- sub[complete.cases(sub[, c(primary_dv, IV1, IV2, IV3)]), ]

    sp <- data.frame(
      iv   = c(IV1, IV2, IV3),
      mean = c(mean(sub[[IV1]]), mean(sub[[IV2]]), mean(sub[[IV3]])),
      sd   = c(sd(sub[[IV1]]),   sd(sub[[IV2]]),   sd(sub[[IV3]]))
    )

    iv1s <- paste0(IV1, "_s"); sub[[iv1s]] <- as.numeric(scale(sub[[IV1]]))
    iv2s <- paste0(IV2, "_s"); sub[[iv2s]] <- as.numeric(scale(sub[[IV2]]))
    iv3s <- paste0(IV3, "_s"); sub[[iv3s]] <- as.numeric(scale(sub[[IV3]]))

    fml <- as.formula(paste0(primary_dv, " ~ ", iv1s, " + ", iv2s, " + ", iv3s))
    fit <- lm(fml, data = sub)

    model_3var[[fp]]        <- fit
    scale_params_3var[[fp]] <- sp
    df_3var[[fp]]           <- sub

    s <- summary(fit)
    message("\n========== fill_plants = ", fp, "  (n = ", nrow(sub), ") ==========")
    message("Formula (scaled IVs): ", deparse(formula(fit)))
    message("R\u00b2 = ", round(s$r.squared, 3),
            "   adj. R\u00b2 = ", round(s$adj.r.squared, 3))
    coef_tbl <- cbind(round(coef(s), 4),
                      round(confint(fit), 3))
    colnames(coef_tbl)[5:6] <- c("2.5%", "97.5%")
    print(coef_tbl)

    if (s$adj.r.squared < 0.15)
      warning("  adj. R\u00b2 < 0.15 for fill_plants = ", fp,
              " — 3D surface will be uninformative. Consider adding IVs.")
  }
}


## 2c. Model diagnostics (both fill_plants levels) ----
{
  library(patchwork)

  for (fp in fp_levels) {
    fit <- model_3var[[fp]]
    sub <- df_3var[[fp]]
    n   <- nrow(sub)
    cook_cut <- 4 / n

    diag_df <- data.frame(
      fitted    = fitted(fit),
      residuals = residuals(fit),
      std_resid = rstandard(fit),
      sqrt_abs  = sqrt(abs(rstandard(fit))),
      cooks     = cooks.distance(fit)
    )

    p_rf <- ggplot(diag_df, aes(fitted, residuals)) +
      geom_point(alpha = 0.5) + geom_hline(yintercept = 0, linetype = "dashed") +
      geom_smooth(method = "loess", se = FALSE, color = "steelblue", formula = y~x) +
      labs(x = "Fitted", y = "Residuals", title = "Residuals vs Fitted") +
      theme_minimal(base_size = 10)

    p_qq <- ggplot(diag_df, aes(sample = std_resid)) +
      stat_qq(alpha = 0.5) + stat_qq_line(color = "steelblue") +
      labs(x = "Theoretical quantiles", y = "Standardised residuals",
           title = "Normal Q-Q") +
      theme_minimal(base_size = 10)

    p_sl <- ggplot(diag_df, aes(fitted, sqrt_abs)) +
      geom_point(alpha = 0.5) +
      geom_smooth(method = "loess", se = FALSE, color = "steelblue", formula = y~x) +
      labs(x = "Fitted", y = "\u221a|Std. residuals|", title = "Scale-Location") +
      theme_minimal(base_size = 10)

    p_ck <- ggplot(diag_df, aes(seq_len(n), cooks)) +
      geom_col(alpha = 0.6) +
      geom_hline(yintercept = cook_cut, linetype = "dashed", color = "red") +
      labs(x = "Observation index", y = "Cook\u2019s D",
           title = paste0("Cook's Distance  (cut = ", round(cook_cut, 4), ")")) +
      theme_minimal(base_size = 10)

    print(
      wrap_plots(p_rf, p_qq, p_sl, p_ck, ncol = 2) +
        plot_annotation(
          title    = paste0("Diagnostics — 3-variable model  |  fill_plants = ", fp),
          subtitle = paste0("n = ", n, ",  adj. R\u00b2 = ",
                            round(summary(fit)$adj.r.squared, 3)),
          theme    = theme_minimal(base_size = 12)
        )
    )

    # VIF (car::vif on the fitted model)
    message("\nVIF — fill_plants = ", fp, ":")
    print(round(car::vif(fit), 2))

    # Save diagnostic plot
    fname <- file.path(model_plot_dir,
                       paste0("diag_3var_fill_plants_", fp, ".png"))
    ggsave(fname, width = 10, height = 8, dpi = 150)
    message("Saved: ", fname)
  }

  # NOTE: the DV is the log ratio log(best_estimate / true), which is unbounded;
  # signed_prop_error (the DV until 2026-12-24) was bounded below at -1.
}


## 2d. 3D visualisation (placeholder — requires plotly or rgl) ----
# Continuous × continuous × continuous → use plotly response surface.
# IV1 on x, IV2 on y (the two top-ranked predictors), z = predicted log_ratio_error.
# IV3 (prop_species) shown via colour of observed points and surface sliders.
# Run this block interactively; static PNG fallback saved for manuscript.
{
  library(plotly)

  for (fp in fp_levels) {
    fit <- model_3var[[fp]]
    sub <- df_3var[[fp]]
    sp  <- scale_params_3var[[fp]]

    iv1_seq <- seq(min(sub[[IV1]]), max(sub[[IV1]]), length.out = 40)
    iv2_seq <- seq(min(sub[[IV2]]), max(sub[[IV2]]), length.out = 40)
    grid    <- expand.grid(IV1 = iv1_seq, IV2 = iv2_seq)
    grid[[paste0(IV1,"_s")]] <- (grid$IV1 - sp$mean[1]) / sp$sd[1]
    grid[[paste0(IV2,"_s")]] <- (grid$IV2 - sp$mean[2]) / sp$sd[2]
    grid[[paste0(IV3,"_s")]] <- 0   # IV3 held at its mean (0 after scaling)
    grid$z <- predict(fit, newdata = grid)
    z_mat  <- matrix(grid$z, 40, 40)

    fig <- plot_ly(x = iv1_seq, y = iv2_seq, z = z_mat, type = "surface") |>
      layout(title = paste0("fill_plants = ", fp),
             scene = list(xaxis = list(title = IV1),
                          yaxis = list(title = IV2),
                          zaxis = list(title = primary_dv)))
    htmlwidgets::saveWidget(fig,
      file.path(model_plot_dir, paste0("surface_3var_fp", fp, ".html")))
  }
}


# =============================================================================
# SECTION 3: EXTENDED MODEL ----

# Expand beyond the 3-variable model to include all predictors that significantly
# improve fit. Interaction terms from Notebook 6 are added here.


## 3a. Full candidate models (both fill_plants levels) + pooled interaction ----
# Two parallel extended models — one per fill_plants level — each using all 8
# final_candidates. Because fill_plants is constant within a subset, the H1
# interaction (fill_plants x prop_species) cannot be fit there; it is fit
# separately on the POOLED data (fill_plants NA rows dropped) so the interaction
# coefficient can be reported and formally tested.
{
  ext_ivs <- final_candidates   # 8 IVs surviving Section 1b

  # Helper: scale a set of IVs in-place, appending "_s" columns.
  scale_ivs <- function(d, ivs) {
    for (v in ivs) d[[paste0(v, "_s")]] <- as.numeric(scale(d[[v]]))
    d
  }

  model_ext        <- list()
  scale_params_ext <- list()
  df_ext           <- list()

  for (fp in fp_levels) {
    sub <- as.data.frame(df_analysis[df_analysis$fill_plants == fp, ])
    sub <- sub[complete.cases(sub[, c(primary_dv, ext_ivs)]), ]
    scale_params_ext[[fp]] <- data.frame(
      iv   = ext_ivs,
      mean = sapply(ext_ivs, function(v) mean(sub[[v]])),
      sd   = sapply(ext_ivs, function(v) sd(sub[[v]]))
    )
    sub <- scale_ivs(sub, ext_ivs)
    fml <- as.formula(paste0(primary_dv, " ~ ",
                             paste0(ext_ivs, "_s", collapse = " + ")))
    fit <- lm(fml, data = sub)
    model_ext[[fp]] <- fit
    df_ext[[fp]]    <- sub

    message("\n===== Extended model | fill_plants = ", fp,
            "  (n = ", nrow(sub), ") =====")
    message("adj. R\u00b2 = ", round(summary(fit)$adj.r.squared, 3),
            "   AIC = ", round(AIC(fit), 1))
    print(car::Anova(fit, type = "II"))
  }

  # --- Pooled model with the explicit H1 interaction term ---
  pooled <- as.data.frame(df_analysis[df_analysis$fill_plants %in% fp_levels, ])
  pooled <- pooled[complete.cases(pooled[, c(primary_dv, ext_ivs)]), ]
  scale_params_pooled <- data.frame(
    iv   = ext_ivs,
    mean = sapply(ext_ivs, function(v) mean(pooled[[v]])),
    sd   = sapply(ext_ivs, function(v) sd(pooled[[v]]))
  )
  pooled <- scale_ivs(pooled, ext_ivs)
  pooled$fill_plants <- factor(pooled$fill_plants, levels = c("FALSE", "TRUE"))
  # Treatment contrasts so fill_plantsTRUE is interpreted vs the FALSE reference.
  contrasts(pooled$fill_plants) <- contr.treatment(2)

  # Predictor whose slope is allowed to differ between fill_plants levels (H1).
  # Was prop_species; now the regional-completeness predictor that replaced it.
  h1_iv <- "chao2_completeness"
  stopifnot(h1_iv %in% ext_ivs)
  fml_pool <- as.formula(paste0(
    primary_dv, " ~ ", paste0(ext_ivs, "_s", collapse = " + "),
    " + fill_plants + fill_plants:", h1_iv, "_s"
  ))
  model_pooled_int <- lm(fml_pool, data = pooled)

  message("\n===== Pooled model + H1 interaction  (n = ", nrow(pooled), ") =====")
  message("adj. R\u00b2 = ", round(summary(model_pooled_int)$adj.r.squared, 3))
  print(car::Anova(model_pooled_int, type = "III")[paste0(h1_iv, "_s:fill_plants"), ])
  message("Interaction beta (", h1_iv, "_s:fill_plantsTRUE) = ",
          round(coef(model_pooled_int)[paste0(h1_iv, "_s:fill_plants2")], 4))
}


## 3b. Model selection (AIC) per fill_plants level ----
# Compare, within each level and on the SAME complete-case rows:
#   Model 0 (intercept), Model 3 (Section 2 three-var), Model F (all 8),
#   Model S (backward stepAIC from F). Select final by AIC + interpret-ability.
{
  model_final <- list()
  aic_tables  <- list()

  for (fp in fp_levels) {
    sub <- df_ext[[fp]]
    m0 <- lm(as.formula(paste0(primary_dv, " ~ 1")), data = sub)
    m3 <- lm(as.formula(paste0(primary_dv, " ~ ",
             paste0(c(IV1, IV2, IV3), "_s", collapse = " + "))), data = sub)
    mF <- model_ext[[fp]]
    mS <- MASS::stepAIC(mF, direction = "backward", trace = FALSE)

    # Biological override: keep comp_median (per-cell completeness; was comp_mean)
    # even if stepAIC drops it.
    if (!("comp_median_s" %in% attr(terms(mS), "term.labels"))) {
      message("  [override] stepAIC dropped comp_median for fill_plants = ", fp,
              "; adding it back (biologically important).")
      mS <- update(mS, . ~ . + comp_median_s)
    }

    aic_tables[[fp]] <- data.frame(
      model = c("M0_null", "M3_threevar", "MF_full", "MS_step"),
      k     = c(length(coef(m0)), length(coef(m3)),
                length(coef(mF)), length(coef(mS))),
      AIC   = c(AIC(m0), AIC(m3), AIC(mF), AIC(mS)),
      adjR2 = c(summary(m0)$adj.r.squared, summary(m3)$adj.r.squared,
                summary(mF)$adj.r.squared, summary(mS)$adj.r.squared)
    )
    aic_tables[[fp]]$dAIC <- aic_tables[[fp]]$AIC - min(aic_tables[[fp]]$AIC)

    # Final = stepAIC-selected model (with any override applied).
    model_final[[fp]] <- mS

    message("\n----- AIC comparison | fill_plants = ", fp, " -----")
    print(aic_tables[[fp]])
    message("Final model terms: ",
            paste(attr(terms(mS), "term.labels"), collapse = " + "))
  }
}


## 3c. Final model diagnostics ----
{
  library(patchwork)

  diag_panel <- function(fit, label) {
    n <- length(residuals(fit)); cut <- 4 / n
    dd <- data.frame(fitted = fitted(fit), residuals = residuals(fit),
                     std = rstandard(fit), sqrt_abs = sqrt(abs(rstandard(fit))),
                     cooks = cooks.distance(fit))
    p1 <- ggplot(dd, aes(fitted, residuals)) + geom_point(alpha = 0.5) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_smooth(method = "loess", se = FALSE, color = "steelblue", formula = y~x) +
      labs(title = "Residuals vs Fitted", x = "Fitted", y = "Residuals") +
      theme_minimal(base_size = 10)
    p2 <- ggplot(dd, aes(sample = std)) + stat_qq(alpha = 0.5) +
      stat_qq_line(color = "steelblue") +
      labs(title = "Normal Q-Q", x = "Theoretical", y = "Std. resid.") +
      theme_minimal(base_size = 10)
    p3 <- ggplot(dd, aes(fitted, sqrt_abs)) + geom_point(alpha = 0.5) +
      geom_smooth(method = "loess", se = FALSE, color = "steelblue", formula = y~x) +
      labs(title = "Scale-Location", x = "Fitted", y = "\u221a|Std. resid.|") +
      theme_minimal(base_size = 10)
    p4 <- ggplot(dd, aes(seq_len(n), cooks)) + geom_col(alpha = 0.6) +
      geom_hline(yintercept = cut, linetype = "dashed", color = "red") +
      labs(title = paste0("Cook's D (cut=", round(cut, 4), ")"),
           x = "Obs", y = "Cook's D") + theme_minimal(base_size = 10)
    wrap_plots(p1, p2, p3, p4, ncol = 2) +
      plot_annotation(title = label, theme = theme_minimal(base_size = 12))
  }

  for (fp in fp_levels) {
    print(diag_panel(model_final[[fp]],
                     paste0("Final extended model | fill_plants = ", fp)))
    message("VIF — final model, fill_plants = ", fp, ":")
    print(round(car::vif(model_final[[fp]]), 2))
    ggsave(file.path(model_plot_dir, paste0("diag_final_fill_plants_", fp, ".png")),
           width = 10, height = 8, dpi = 150)
  }

}


## 3d. Final coefficient table ----
# One tidy table per fill_plants level: scaled beta (per 1 SD), original-unit
# beta (= beta_scaled / sd), 95% CI, SE, t, p, plus a plain-language reading.
{
  coef_table_list <- list()

  for (fp in fp_levels) {
    fit <- model_final[[fp]]
    sp  <- scale_params_ext[[fp]]
    sm  <- summary(fit)$coefficients
    ci  <- confint(fit)
    terms_s <- rownames(sm)

    # Map "<iv>_s" back to raw IV + its SD for original-unit conversion.
    raw_iv <- sub("_s$", "", terms_s)
    sd_iv  <- sp$sd[match(raw_iv, sp$iv)]   # NA for intercept

    tbl <- data.frame(
      predictor     = terms_s,
      beta_scaled   = round(sm[, "Estimate"], 4),
      beta_original = round(ifelse(is.na(sd_iv), NA, sm[, "Estimate"] / sd_iv), 5),
      ci_lo         = round(ci[, 1], 4),
      ci_hi         = round(ci[, 2], 4),
      SE            = round(sm[, "Std. Error"], 4),
      t             = round(sm[, "t value"], 2),
      p             = signif(sm[, "Pr(>|t|)"], 3),
      stringsAsFactors = FALSE
    )
    tbl$sig <- ifelse(tbl$p < 0.05, "*", "")
    tbl$plain <- ifelse(
      is.na(sd_iv), "",
      paste0("+1 SD in ", raw_iv, " -> ",
             sprintf("%+.1f", expm1(sm[, "Estimate"]) * 100),
             "% change in the expected estimate / true ratio"))
    rownames(tbl) <- NULL
    coef_table_list[[fp]] <- tbl

    message("\n----- Coefficient table | fill_plants = ", fp, " -----")
    print(tbl)
  }

  # Combine for export (tag the fill_plants level).
  coef_table <- do.call(rbind, lapply(fp_levels, function(fp) {
    cbind(fill_plants = fp, coef_table_list[[fp]])
  }))
  rownames(coef_table) <- NULL
}


# =============================================================================
# SECTION 3e: LEAVE-ONE-DESIGN-OUT CROSS-VALIDATION ----
#
# The sample datasets are replicate draws of a limited number of sampling
# DESIGNS (one recipe: number of cells, completeness profile, evenness,
# clustering). Replicates of a design share part of the surrogate's error, so
#   (i)  they are not independent rows (standard errors, p-values and the lm
#        prediction intervals above are too optimistic), and
#   (ii) a model scored on a replicate of a design it was trained on is scored
#        on the easy case. A real organism is a design the model has never seen.
# Here each design is held out in turn, with ALL of its replicates. The WHOLE
# fitting procedure of Sections 2b-3b is repeated on the remaining designs
# (centring/scaling, the null / three-variable / full models, backward stepAIC
# and the comp_median override) and the held-out rows are predicted.
# This section only REPORTS predictive performance on unseen designs; it does not
# change model_final. With one row per design it reduces to leave-one-out.

#' Fit the candidate extension models on one training set
#'
#' Same steps as Sections 2b, 3a and 3b: predictors are centred and scaled on the
#' training rows, then the null (M0), three-variable (M3) and full (MF) models
#' are fitted, and MS is the backward stepAIC selection from MF with `keep_iv`
#' added back if it was dropped. Models are built with do.call() so that the
#' training data travel inside the model call (stepAIC() and update() re-evaluate
#' that call, which fails inside a function when the data are a local variable).
#'
#' @param train data.frame of training rows (raw, unscaled predictors).
#' @param dv Character. Response column.
#' @param ivs Character vector. Predictors offered to the full model.
#' @param ivs_three Character vector. Predictors of the three-variable model.
#' @param keep_iv Character. Predictor always kept in MS (NULL for none).
#' @return list: models (M0_null, M3_threevar, MF_full, MS_step), scale_params
#'   (iv, mean, sd of the training rows) and dropped_ivs (predictors constant in
#'   the training rows, or linearly dependent on the others there; left out).
fit_extension_candidates <- function(train, dv, ivs, ivs_three, keep_iv = "comp_median") {
  scale_params <- data.frame(
    iv   = ivs,
    mean = vapply(ivs, function(v) mean(train[[v]]), numeric(1)),
    sd   = vapply(ivs, function(v) stats::sd(train[[v]]), numeric(1)),
    stringsAsFactors = FALSE
  )
  # A predictor that is constant in the training rows cannot be scaled or fitted
  dropped_ivs <- scale_params$iv[!is.finite(scale_params$sd) | scale_params$sd == 0]
  ivs_fit     <- setdiff(ivs, dropped_ivs)
  train_s     <- scale_with_params(train, scale_params)

  fit_lm <- function(rhs_ivs) {
    rhs <- if (length(rhs_ivs) == 0) "1" else paste0(rhs_ivs, "_s", collapse = " + ")
    fit <- do.call("lm", list(formula = stats::as.formula(paste(dv, "~", rhs)), data = train_s))
    # A predictor that is a linear combination of the others in these rows gets
    # an NA coefficient. Leave it out and refit, so that held-out predictions
    # come from a full-rank model (it is reported in dropped_ivs).
    aliased <- sub("_s$", "", names(which(is.na(stats::coef(fit)))))
    if (length(aliased) == 0) return(fit)
    dropped_ivs <<- union(dropped_ivs, aliased)
    fit_lm(setdiff(rhs_ivs, aliased))
  }
  M0_null     <- fit_lm(character(0))
  M3_threevar <- fit_lm(intersect(ivs_three, ivs_fit))
  MF_full     <- fit_lm(ivs_fit)
  MS_step     <- MASS::stepAIC(MF_full, direction = "backward", trace = FALSE)
  if (!is.null(keep_iv) && keep_iv %in% ivs_fit &&
      !(paste0(keep_iv, "_s") %in% attr(stats::terms(MS_step), "term.labels"))) {
    MS_step <- stats::update(MS_step, stats::as.formula(paste0(". ~ . + ", keep_iv, "_s")))
  }
  list(models = list(M0_null = M0_null, M3_threevar = M3_threevar,
                     MF_full = MF_full, MS_step = MS_step),
       scale_params = scale_params, dropped_ivs = dropped_ivs)
}

#' Centre and scale predictors with given parameters
#'
#' @param d data.frame with the raw predictor columns.
#' @param scale_params data.frame with columns iv, mean, sd.
#' @return d with a "<iv>_s" column added for every predictor in scale_params.
scale_with_params <- function(d, scale_params) {
  for (i in seq_len(nrow(scale_params))) {
    v <- scale_params$iv[i]
    d[[paste0(v, "_s")]] <- (d[[v]] - scale_params$mean[i]) / scale_params$sd[i]
  }
  d
}

#' Leave-one-design-out cross-validation of the extension-model procedure
#'
#' @param data data.frame of complete-case modelling rows (raw predictors).
#' @param design_col Character. Column identifying the sampling design; all rows
#'   of a design are held out together.
#' @param dv,ivs,ivs_three,keep_iv Passed to fit_extension_candidates().
#' @param id_col Character. Column identifying the row (sample dataset).
#' @param level Level of the lm prediction interval whose coverage is checked.
#' @param verbose Logical. Print progress.
#' @return list: predictions (one row per held-out row x model: design, id,
#'   model, observed, predicted, lwr, upr, n_train, n_train_designs) and terms
#'   (the predictors stepAIC kept in each fold: design, term).
lodo_cv <- function(data, design_col, dv, ivs, ivs_three, keep_iv = "comp_median",
                    id_col = "input_file", level = 0.95, verbose = TRUE) {
  designs <- unique(as.character(data[[design_col]]))
  if (length(designs) < 3) stop("Leave-one-design-out needs at least 3 designs; found ", length(designs), ".")
  predictions <- list()
  terms_kept  <- list()
  for (design in designs) {
    held_out <- as.character(data[[design_col]]) == design
    train    <- data[!held_out, , drop = FALSE]
    test     <- data[held_out, , drop = FALSE]
    # The full model needs more training rows than coefficients
    if (nrow(train) < length(ivs) + 3) {
      stop("Too few training rows (", nrow(train), ") when design '", design, "' is held out.")
    }
    fold   <- fit_extension_candidates(train, dv, ivs, ivs_three, keep_iv)
    test_s <- scale_with_params(test, fold$scale_params)
    for (model_name in names(fold$models)) {
      pr <- stats::predict(fold$models[[model_name]], newdata = test_s,
                           interval = "prediction", level = level)
      predictions[[length(predictions) + 1]] <- data.frame(
        design = design, id = as.character(test[[id_col]]), model = model_name,
        observed = test[[dv]], predicted = pr[, "fit"], lwr = pr[, "lwr"], upr = pr[, "upr"],
        n_train = nrow(train), n_train_designs = length(designs) - 1L,
        stringsAsFactors = FALSE
      )
    }
    kept <- sub("_s$", "", attr(stats::terms(fold$models$MS_step), "term.labels"))
    terms_kept[[length(terms_kept) + 1]] <- data.frame(
      design = design, term = if (length(kept)) kept else NA_character_, stringsAsFactors = FALSE
    )
    if (verbose && length(fold$dropped_ivs) > 0) {
      message("  design '", design, "' held out: constant or collinear in the training rows, not fitted: ",
              paste(fold$dropped_ivs, collapse = ", "))
    }
  }
  if (verbose) message("  ", length(designs), " designs held out in turn (", nrow(data), " rows).")
  list(predictions = do.call(rbind, predictions), terms = do.call(rbind, terms_kept))
}

#' Summarise leave-one-design-out predictions, one row per model
#'
#' @param predictions The predictions element of lodo_cv().
#' @param apparent_rmse Named numeric vector: in-sample RMSE of each model fitted
#'   on all rows (for comparison with the cross-validated RMSE).
#' @param signed_error Logical. TRUE if the response is the signed proportional
#'   error (estimate - true) / true, so the error of the CORRECTED estimate,
#'   estimate / (1 + predicted error), can be computed. Also TRUE for the log
#'   ratio (see response); FALSE switches the corrected-estimate columns off.
#' @param response "signed": observed/predicted are the signed proportional
#'   error e, corrected estimate = estimate / (1 + e). "log_ratio": they are
#'   r = log(estimate / true), corrected estimate = estimate / exp(r).
#' @return data.frame: model, n_rows, n_designs, rmse_apparent, rmse_cv, mae_cv,
#'   mean_error_cv (predicted - observed), r2_cv (1 - SSE / SSE of the null
#'   model, both cross-validated), pi_coverage (share of held-out rows inside the
#'   lm prediction interval), median_abs_error_uncorrected (median |surrogate
#'   proportional error|) and median_abs_error_corrected (median |proportional
#'   error| of the estimate after correction with the held-out prediction),
#'   rmse_log_corrected (RMSE of log(corrected estimate / true richness); the
#'   two responses are comparable on this column) and n_uncorrectable (rows whose
#'   correction is undefined; they are left out of the two corrected columns).
lodo_summary <- function(predictions, apparent_rmse = NULL, signed_error = TRUE,
                         response = c("signed", "log_ratio")) {
  response <- match.arg(response)
  sse_null <- sum((predictions$predicted - predictions$observed)[predictions$model == "M0_null"]^2)
  out <- lapply(split(predictions, predictions$model), function(p) {
    err <- p$predicted - p$observed
    # Corrected estimate / truth = (1 + observed error) / (1 + predicted error)
    # (signed response; not defined when 1 + predicted error <= 0). For the
    # log-ratio response it is exp(observed - predicted), always defined.
    log_corrected <- if (response == "log_ratio") {
      p$observed - p$predicted
    } else {
      suppressWarnings(ifelse((1 + p$predicted) > 0,
                              log((1 + p$observed) / (1 + p$predicted)), NA_real_))
    }
    corrected <- expm1(log_corrected)
    # Surrogate's own (uncorrected) proportional error, on the signed scale
    observed_signed <- if (response == "log_ratio") expm1(p$observed) else p$observed
    data.frame(
      model         = p$model[1],
      n_rows        = nrow(p),
      n_designs     = length(unique(p$design)),
      rmse_apparent = if (is.null(apparent_rmse)) NA_real_ else unname(apparent_rmse[p$model[1]]),
      rmse_cv       = sqrt(mean(err^2)),
      mae_cv        = mean(abs(err)),
      mean_error_cv = mean(err),
      r2_cv         = 1 - sum(err^2) / sse_null,
      pi_coverage   = mean(p$observed >= p$lwr & p$observed <= p$upr),
      median_abs_error_uncorrected = if (signed_error) stats::median(abs(observed_signed)) else NA_real_,
      median_abs_error_corrected   = if (signed_error) stats::median(abs(corrected), na.rm = TRUE) else NA_real_,
      rmse_log_corrected = if (signed_error) sqrt(mean(log_corrected^2, na.rm = TRUE)) else NA_real_,
      n_uncorrectable = if (signed_error) sum(is.na(corrected)) else NA_integer_,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, out)
  out <- out[match(c("M0_null", "M3_threevar", "MF_full", "MS_step"), out$model), ]
  rownames(out) <- NULL
  out
}

{
  # Column identifying the sampling design. `scenario` (sample scenario + set,
  # e.g. "n05a-fewCellBlocks", "blatt-roachLike2", "even_run1-variedSiteEvenness")
  # is shared by every replicate of a design and differs between designs.
  design_col <- "scenario"
  if (!design_col %in% names(df_analysis)) stop("Design column '", design_col, "' is not in df_analysis.")
  if (anyNA(df_analysis[[design_col]])) stop("Design column '", design_col, "' has missing values.")
  # Cross-check against the sample file names (design name + timestamp): a design
  # ID covering several file-name stems may be merging different designs.
  # Anchored on the timestamp: "\\.sample.*$" would cut
  # "Endemism.sample_sample_variEndemSampling.sample_<stamp>.RData" at the first ".sample"
  file_stem <- sub("\\.sample_[0-9]{8}_[0-9]{6}\\.RData$", "", df_analysis$input_file)
  stems_per_design <- tapply(file_stem, as.character(df_analysis[[design_col]]),
                             function(x) length(unique(x)))
  if (any(stems_per_design > 1)) {
    warning("Design ID(s) covering more than one sample file-name stem (check that '", design_col,
            "' separates the designs): ",
            paste(names(stems_per_design)[stems_per_design > 1], collapse = ", "), call. = FALSE)
  }

  lodo_predictions <- list()
  lodo_summaries   <- list()
  lodo_terms       <- list()

  for (fp in fp_levels) {
    dat <- df_ext[[fp]]                      # complete cases used for model_final
    rows_per_design <- table(as.character(dat[[design_col]]))
    message("\n===== Leave-one-design-out CV | fill_plants = ", fp, " =====")
    message("  ", nrow(dat), " rows in ", length(rows_per_design), " designs (",
            min(rows_per_design), "-", max(rows_per_design), " rows per design)",
            if (all(rows_per_design == 1)) "; one row per design, so this is ordinary leave-one-out." else ".")

    # The procedure on ALL rows must reproduce model_final (same steps as 3b)
    full_fit <- fit_extension_candidates(dat, primary_dv, ext_ivs, c(IV1, IV2, IV3))
    if (!isTRUE(all.equal(coef(full_fit$models$MS_step), coef(model_final[[fp]])))) {
      warning("fit_extension_candidates() does not reproduce model_final for fill_plants = ", fp,
              ": the cross-validation is not validating the procedure of Section 3b.", call. = FALSE)
    }
    apparent_rmse <- vapply(full_fit$models, function(m) sqrt(mean(stats::residuals(m)^2)), numeric(1))

    cv <- lodo_cv(dat, design_col, primary_dv, ext_ivs, c(IV1, IV2, IV3))
    lodo_predictions[[fp]] <- cbind(fill_plants = fp, cv$predictions)
    lodo_summaries[[fp]]   <- cbind(fill_plants = fp,
                                    lodo_summary(cv$predictions, apparent_rmse,
                                                 response = "log_ratio"))
    # How often each predictor survived stepAIC across the folds (selection stability)
    term_freq <- as.data.frame(table(term = cv$terms$term), stringsAsFactors = FALSE)
    names(term_freq)[2] <- "folds_selected"
    term_freq$n_folds          <- length(rows_per_design)
    term_freq$in_final_model   <- paste0(term_freq$term, "_s") %in% attr(terms(model_final[[fp]]), "term.labels")
    lodo_terms[[fp]] <- cbind(fill_plants = fp, term_freq[order(-term_freq$folds_selected), ])

    print(lodo_summaries[[fp]], digits = 3, row.names = FALSE)
    message("  Predictors kept by stepAIC, number of folds out of ", length(rows_per_design), ":")
    print(lodo_terms[[fp]][, c("term", "folds_selected", "in_final_model")], row.names = FALSE)
  }

  lodo_summary_table     <- do.call(rbind, lodo_summaries)
  lodo_predictions_table <- do.call(rbind, lodo_predictions)
  lodo_terms_table       <- do.call(rbind, lodo_terms)
  rownames(lodo_summary_table) <- rownames(lodo_predictions_table) <- rownames(lodo_terms_table) <- NULL
  write.csv(lodo_summary_table, file.path(results_folder, "p_model_lodo_cv_summary.csv"), row.names = FALSE)
  write.csv(lodo_predictions_table, file.path(results_folder, "p_model_lodo_cv_predictions.csv"), row.names = FALSE)
  write.csv(lodo_terms_table, file.path(results_folder, "p_model_lodo_cv_terms.csv"), row.names = FALSE)
  message("Leave-one-design-out results written to ", results_folder,
          " (p_model_lodo_cv_summary / _predictions / _terms .csv)")

  # Observed vs predicted for held-out designs, final procedure (MS_step)
  lodo_plot_data <- lodo_predictions_table[lodo_predictions_table$model == "MS_step", ]
  print(
    ggplot(lodo_plot_data, aes(predicted, observed)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
      geom_point(alpha = 0.6) +
      facet_wrap(~ fill_plants, labeller = label_both) +
      labs(x = paste("Predicted", primary_dv, "(design held out)"),
           y = paste("Observed", primary_dv),
           title = "Leave-one-design-out predictions, stepAIC procedure")
  )
  ggsave(file.path(model_plot_dir, "lodo_cv_observed_vs_predicted.png"),
         width = 9, height = 5, dpi = 150)
}


# =============================================================================
# SECTION 3f: RESPONSE SCALE - SIGNED ERROR vs LOG RATIO ----
#
# The extension model predicts the surrogate's signed proportional error,
#   e = (estimate - true) / true,
# and the estimate is corrected by dividing by (1 + e). Where the surrogate
# underestimates strongly (e near -0.7 in the few-cell designs) that division is
# very sensitive: 1 + e = 0.3, so a prediction that is off by 0.1 moves the
# corrected richness by a third or more, and a predicted e <= -1 cannot be used
# at all. The alternative response is the log ratio,
#   r = log(estimate / true) = log(1 + e),
# with the correction estimate / exp(r): always positive, and prediction errors
# act multiplicatively on richness, the scale the result is reported on.
# Both responses go through the same leave-one-design-out procedure (Section 3e;
# predictors are re-selected for each response) and are compared on what matters,
# the CORRECTED estimate of held-out designs:
#   rmse_log_corrected          RMSE of log(corrected estimate / true richness)
#   median_abs_error_corrected  median |corrected estimate / true - 1|
#   n_uncorrectable             held-out rows with 1 + predicted e <= 0 (these
#                               are left out of the two columns above)
# r2_cv and pi_coverage are on each response's own scale.
# Since 2026-12-24 the log ratio is the production response (primary_dv); this
# section keeps the comparison with the signed error used before.
{
  stopifnot(identical(primary_dv, "log_ratio_error"), exists("lodo_predictions"))
  signed_dv            <- "signed_prop_error"
  response_comparison  <- list()
  comparison_cols <- c("model", "n_rows", "n_designs", "r2_cv", "pi_coverage",
                       "median_abs_error_uncorrected", "median_abs_error_corrected",
                       "rmse_log_corrected", "n_uncorrectable")

  for (fp in fp_levels) {
    dat <- df_ext[[fp]]
    message("\n===== Response scale | fill_plants = ", fp, " (", nrow(dat), " rows) =====")
    full_fit_signed <- fit_extension_candidates(dat, signed_dv, ext_ivs, c(IV1, IV2, IV3))
    cv_signed       <- lodo_cv(dat, design_col, signed_dv, ext_ivs, c(IV1, IV2, IV3))
    # Log-ratio predictions of the same rows, from Section 3e
    log_pred <- lodo_predictions[[fp]][, names(cv_signed$predictions)]

    response_comparison[[fp]] <- rbind(
      cbind(fill_plants = fp, response = signed_dv,
            lodo_summary(cv_signed$predictions, response = "signed")[, comparison_cols]),
      cbind(fill_plants = fp, response = primary_dv,
            lodo_summary(log_pred, response = "log_ratio")[, comparison_cols])
    )
    print(response_comparison[[fp]], digits = 3, row.names = FALSE)
    message("  Predictors stepAIC keeps on all rows - signed error: ",
            paste(sub("_s$", "", attr(terms(full_fit_signed$models$MS_step), "term.labels")), collapse = ", "),
            " | log ratio: ",
            paste(sub("_s$", "", attr(terms(model_final[[fp]]), "term.labels")), collapse = ", "))
    final_rows <- response_comparison[[fp]][response_comparison[[fp]]$model == "MS_step", ]
    message("  stepAIC procedure on held-out designs, RMSE of log(corrected / true): ",
            paste0(final_rows$response, " = ", round(final_rows$rmse_log_corrected, 3),
                   " (", final_rows$n_uncorrectable, " uncorrectable)", collapse = "; "))
  }

  response_comparison_table <- do.call(rbind, response_comparison)
  rownames(response_comparison_table) <- NULL
  write.csv(response_comparison_table,
            file.path(results_folder, "p_model_lodo_cv_response_comparison.csv"), row.names = FALSE)
  message("Response-scale comparison written to ",
          file.path(results_folder, "p_model_lodo_cv_response_comparison.csv"))
}


# =============================================================================
# SECTION 4: PREDICTION FUNCTION AND WORKED EXAMPLES ----

# Uses model_final: the stepAIC-selected model for each fill_plants level, with
# the comp_median override. Which predictors survive is re-determined at each refit.
# CAVEAT: the completeness-family predictors are jointly collinear (VIF > 10 in
# the FALSE model), so INDIVIDUAL coefficients are unstable and must NOT be read
# as marginal effects — the model is fit-for-purpose for prediction only.

## 4a. Training ranges + medians (for extrapolation checks & example defaults) ----
{
  pred_ranges <- setNames(lapply(fp_levels, function(fp) {
    d <- df_ext[[fp]]
    data.frame(iv = ext_ivs,
               min = sapply(ext_ivs, function(v) min(d[[v]])),
               max = sapply(ext_ivs, function(v) max(d[[v]])))
  }), fp_levels)

  train_median <- setNames(lapply(fp_levels, function(fp) {
    setNames(sapply(ext_ivs, function(v) median(df_ext[[fp]][[v]])), ext_ivs)
  }), fp_levels)
}

## 4b. Prediction function ----
# newdata: data.frame with RAW (unscaled) columns for all 8 ext_ivs.
# fill_plants: which model to apply ("FALSE" or "TRUE").
# Returns point estimate + interval; warns on extrapolation beyond training range.
predict_missing_prop <- function(newdata, fill_plants = c("FALSE", "TRUE"),
                                  interval = c("prediction", "confidence"),
                                  level = 0.95) {
  fill_plants <- match.arg(fill_plants)
  interval    <- match.arg(interval)
  fit <- model_final[[fill_plants]]
  sp  <- scale_params_ext[[fill_plants]]
  rng <- pred_ranges[[fill_plants]]

  newdata <- as.data.frame(newdata)
  missing_iv <- setdiff(ext_ivs, names(newdata))
  if (length(missing_iv))
    stop("newdata missing required IV column(s): ", paste(missing_iv, collapse = ", "))

  # Scale each raw IV with the training mean/sd; flag extrapolation.
  scaled  <- data.frame(row.names = seq_len(nrow(newdata)))
  warn_iv <- character(0)
  for (i in seq_len(nrow(sp))) {
    v   <- sp$iv[i]
    raw <- newdata[[v]]
    lo  <- rng$min[rng$iv == v]; hi <- rng$max[rng$iv == v]
    if (any(raw < lo | raw > hi, na.rm = TRUE)) warn_iv <- c(warn_iv, v)
    scaled[[paste0(v, "_s")]] <- (raw - sp$mean[i]) / sp$sd[i]
  }
  if (length(warn_iv))
    warning("Extrapolation: input(s) outside training range for ",
            paste(warn_iv, collapse = ", "),
            " (fill_plants = ", fill_plants, "). Prediction is unreliable.")

  pr <- predict(fit, newdata = scaled, interval = interval, level = level)
  data.frame(fill_plants = fill_plants,
             # predicted on the log-ratio scale, returned as proportional error
             pred_signed_prop_error = round(expm1(pr[, "fit"]), 4),
             lwr = round(expm1(pr[, "lwr"]), 4),
             upr = round(expm1(pr[, "upr"]), 4))
}

## 4c. Worked examples ----
# Vary the sampling-quality IVs (n_grid_cells, comp_mean, prop_species) across
# their 10th / 50th / 90th training percentiles; hold the rest at the median.
{
  qtl <- function(fp, v, p) as.numeric(quantile(df_ext[[fp]][[v]], p))
  make_example <- function(fp, p, label) {
    x <- as.list(train_median[[fp]])
    for (v in c("n_grid_cells", "comp_median", "chao2_completeness")) x[[v]] <- qtl(fp, v, p)
    cbind(scenario = label, as.data.frame(x, stringsAsFactors = FALSE))
  }

  # Build the poor/medium/well gradient on the FALSE training distribution and
  # score it under BOTH models, so the effect of plant filling is visible.
  examples <- rbind(
    make_example("FALSE", 0.10, "poor"),
    make_example("FALSE", 0.50, "medium"),
    make_example("FALSE", 0.90, "well")
  )

  worked <- do.call(rbind, lapply(fp_levels, function(fp) {
    cbind(examples[, "scenario", drop = FALSE],
          predict_missing_prop(examples[, ext_ivs], fill_plants = fp))
  }))
  message("\n----- Worked examples (predicted signed_prop_error + 95% PI) -----")
  print(worked)

  # Example 4 — real Peruvian Blattodea (roach) dataset.
  # Completeness IVs come from the observed occurrence data (roach_completeness,
  # computed in Script 5). The remaining IVs would likewise be computed from the
  # real dataset; here they default to training medians and are flagged.
  real_example <- tryCatch({
    rc <- compute_completeness_stats(
      compute_site_completeness(roach_occ, true_richness))
    x <- as.list(train_median[["FALSE"]])
    x$comp_median <- rc$comp_median; x$comp_sd <- rc$comp_sd
    x$comp_spread <- rc$comp_spread
    message("\n----- Example 4: real roach dataset (comp_* observed; other IVs = training median) -----")
    predict_missing_prop(as.data.frame(x)[, ext_ivs], fill_plants = "FALSE")
  }, error = function(e) {
    message("Example 4 skipped (need roach_occ + true_richness from Script 5): ",
            conditionMessage(e))
    NULL
  })
  if (!is.null(real_example)) print(real_example)
}

## 4d. Sensitivity sweep (marginal contribution of prop_species) ----
# Sweep prop_species across its observed range, holding other IVs at the median,
# under both fill_plants models. Shows the H1 flattening as a prediction curve.
{
  sweep_v <- "chao2_completeness"   # regional-completeness predictor (was prop_species)
  sweep_df <- do.call(rbind, lapply(fp_levels, function(fp) {
    seqv <- seq(pred_ranges[[fp]]$min[pred_ranges[[fp]]$iv == sweep_v],
                pred_ranges[[fp]]$max[pred_ranges[[fp]]$iv == sweep_v],
                length.out = 60)
    nd <- as.data.frame(lapply(train_median[[fp]], rep, length(seqv)))
    nd[[sweep_v]] <- seqv
    cbind(sweep_value = seqv,
          suppressWarnings(predict_missing_prop(nd[, ext_ivs], fill_plants = fp)))
  }))

  print(
    ggplot(sweep_df, aes(sweep_value, pred_signed_prop_error, color = fill_plants)) +
      geom_ribbon(aes(ymin = lwr, ymax = upr, fill = fill_plants),
                  alpha = 0.15, color = NA) +
      geom_line(linewidth = 1) +
      scale_color_manual(values = c("FALSE" = "grey40", "TRUE" = "#1b9e77")) +
      scale_fill_manual(values = c("FALSE" = "grey40", "TRUE" = "#1b9e77")) +
      labs(x = paste0(sweep_v, " (regional Chao2 completeness)"),
           y = "Predicted signed_prop_error",
           title = paste0("Sensitivity: predicted error vs ", sweep_v),
           subtitle = "Other IVs held at training median; band = 95% prediction interval") +
      theme_minimal(base_size = 11)
  )
  ggsave(file.path(model_plot_dir, paste0("sensitivity_", sweep_v, ".png")),
         width = 8, height = 5, dpi = 150)
}


# =============================================================================
# SECTION 4e: TOTAL EXPECTED SPECIES FROM SIMULATION RESULTS ----
# Apply the two final per-fill_plants models (model_final[["FALSE"]] and
# model_final[["TRUE"]]) to the sensitivity-test results to recover the total
# (true) expected richness implied by each sampled best_estimate.
#
# --- IV mapping (results column -> model IV) and transforms --------------------
#   chao2_completeness     -> chao2_completeness      (as-is; replaced prop_species)
#   ratio_sdlog            -> ratio_sdlog             (as-is)
#   n_grid_cells           -> n_grid_cells            (already LOG in df_analysis)
#   sample_mean_range_size -> sample_mean_range_size  (as-is)
#   delta_meanlog          -> delta_meanlog           (as-is)
#   comp_spread/comp_median/comp_sd -> taken as-is from df_analysis, i.e. the SAME
#     values the models were trained on. (Until 2026-12-16 this section read
#     p_comparison_results.csv and rebuilt them from the sampling design with
#     build_comp_stats(), which did not match the training predictors.)
# Only n_grid_cells is log-transformed: training-vs-results ranges match under
# log (log(6) = 1.792, log(2000) = 7.601); every other numeric IV is on native
# scale. The comp_* stats live on the [0, 1] completeness scale (never logged).
# predict_missing_prop() centres/scales internally with scale_params_ext, so IVs
# are passed here in raw (pre-scaling but post-log) units.
#
# --- Log-ratio DV and inverting to a species count ----------------------------
# model_final is fitted to log_ratio_error = log(best_estimate / true) (primary_dv;
# see SETUP), so predictor selection and the fitted model share one target.
# Predictions are converted to the proportional error e = exp(log ratio) - 1, and
#     total_expected = best_estimate / (1 + e) = best_estimate / exp(log ratio).
# Positive predicted error -> the surrogate overestimates (total < best_estimate);
# negative -> it underestimates (total > best_estimate). Because total decreases
# in the error, the LOWER total bound comes from the UPPER error bound and vice
# versa. 1 + e is always positive, so every run gets a total. Back-transformed
# from the log scale, the total is a median rather than a mean prediction.

#' Construct completeness summary stats from the sampling design
#'
#' NO LONGER USED by this script (see the IV-mapping note above); kept for
#' reference.
#'
#' Builds the three completeness predictors (comp_mean, comp_spread, comp_sd)
#' that the models expect but that are not stored directly in the results table.
#' Logic mirrors how the sampler generates per-site completeness:
#' \itemize{
#'   \item \code{even}: perfect evenness, so spread = 0, mean = prop_species,
#'     sd = 0.
#'   \item \code{low} / \code{veryLow}: completeness is spread between a floor and
#'     prop_species. When \code{completeness_floor} is supplied the spread is
#'     \code{prop_species - completeness_floor}; otherwise it defaults to
#'     \code{prop_species - prop_species / divisor} (divisor = 2 for "low",
#'     10 for "veryLow"). The mean sits at the midpoint and the sd assumes a
#'     uniform distribution over the spread (sd = spread / sqrt(12)).
#' }
#'
#' @param sampling_evenness character vector: "even", "low", or "veryLow".
#' @param prop_species numeric vector of community representation.
#' @param completeness_floor numeric vector; NA where undefined.
#' @return data.frame with columns comp_mean, comp_spread, comp_sd.
build_comp_stats <- function(sampling_evenness, prop_species, completeness_floor) {
  n           <- length(prop_species)
  comp_spread <- numeric(n)
  comp_mean   <- numeric(n)
  comp_sd     <- numeric(n)

  for (i in seq_len(n)) {
    sampling_evenness_i  <- sampling_evenness[i]
    prop_species_i       <- prop_species[i]
    completeness_floor_i <- completeness_floor[i]

    if (identical(sampling_evenness_i, "even")) {
      # Perfectly even sampling: no spread in per-site completeness.
      comp_spread[i] <- 0
      comp_mean[i]   <- prop_species_i
      comp_sd[i]     <- 0
    } else {
      # "low" halves prop_species; "veryLow" divides by 10 for the default spread.
      divisor <- if (identical(sampling_evenness_i, "veryLow")) 10 else 2
      if (!is.na(completeness_floor_i)) {
        comp_spread[i] <- prop_species_i - completeness_floor_i
      } else {
        comp_spread[i] <- prop_species_i - prop_species_i / divisor
      }
      comp_mean[i] <- prop_species_i - comp_spread[i] / 2
      # Uniform over an interval of width comp_spread -> sd = width / sqrt(12).
      comp_sd[i]   <- comp_spread[i] / sqrt(12)
    }
  }

  data.frame(comp_mean = comp_mean, comp_spread = comp_spread, comp_sd = comp_sd)
}

{
  verbose <- TRUE
  fp_results <- file.path(results_folder, "p_df_analysis.csv")
  if (verbose) message("Scoring the analysis table already in memory (", fp_results, ")")
  # df_analysis holds every predictor exactly as the models saw it (n_grid_cells
  # and trueSpeciesRichness on the log scale).
  res_sim <- as.data.frame(df_analysis)

  # Keep only rows that map to one of the two fitted models and have an estimate.
  keep <- res_sim$fill_plants %in% fp_levels & !is.na(res_sim$best_estimate)
  n_drop <- sum(!keep)
  if (verbose && n_drop > 0)
    message("Dropping ", n_drop, " row(s) with NA fill_plants / best_estimate ",
            "(no matching model).")
  res_pred <- res_sim[keep, ]
  # Back to a species count for the output table and the reference line below
  res_pred$trueSpeciesRichness <- exp(res_pred$trueSpeciesRichness)

  # Completeness predictors: the training values, straight from df_analysis.
  comp <- res_pred[, c("comp_median", "comp_spread", "comp_sd")]
  # (previously: build_comp_stats(sampling_evenness, prop_species,
  #  completeness_floor) on the design values in p_comparison_results.csv)

  # Assemble raw (pre-scaling) IVs in the units the models were trained on.
  newdata <- data.frame(
    comp_spread            = comp$comp_spread,
    comp_median            = comp$comp_median,
    chao2_completeness     = res_pred$chao2_completeness,
    ratio_sdlog            = res_pred$ratio_sdlog,
    n_grid_cells           = res_pred$n_grid_cells,   # already log-transformed
    comp_sd                = comp$comp_sd,
    sample_mean_range_size = res_pred$sample_mean_range_size,
    delta_meanlog          = res_pred$delta_meanlog
  )

  # Every predictor the models were offered must be present for scaling below.
  stopifnot(all(ext_ivs %in% names(newdata)))

  # The models applied to real data by SamplingExtensionModel.R. Refit from the raw
  # estimate and truth as a consistency check: must reproduce model_final.
  stopifnot(identical(primary_dv, "log_ratio_error"))
  model_log_ratio <- list()
  for (fp in fp_levels) {
    train_fp <- df_ext[[fp]]
    train_fp$log_ratio_error <- log(train_fp$best_estimate) - train_fp$trueSpeciesRichness  # truth is stored as log
    rhs   <- attr(terms(model_final[[fp]]), "term.labels")
    fml_r <- reformulate(rhs, response = "log_ratio_error")
    model_log_ratio[[fp]] <- lm(fml_r, data = train_fp)
    stopifnot(isTRUE(all.equal(coef(model_log_ratio[[fp]]), coef(model_final[[fp]]))))
    if (verbose) message("Log-ratio model (matches model_final) | fill_plants = ", fp,
                         "  (adj R\u00b2 = ",
                         round(summary(model_log_ratio[[fp]])$adj.r.squared, 3), ")")
  }

  # Predict the log ratio + 95% prediction interval, converted to proportional error.
  # Scale each raw IV with the training mean/sd from scale_params_ext.
  pred <- data.frame(pred_signed = rep(NA_real_, nrow(newdata)),
                     pred_lwr = NA_real_, pred_upr = NA_real_)
  for (fp in fp_levels) {
    idx <- res_pred$fill_plants == fp
    if (!any(idx)) next
    if (verbose) message("Predicting ", sum(idx), " row(s) with model_log_ratio[[\"",
                         fp, "\"]].")
    sp     <- scale_params_ext[[fp]]
    scaled <- data.frame(row.names = seq_len(sum(idx)))
    for (i in seq_len(nrow(sp)))
      scaled[[paste0(sp$iv[i], "_s")]] <-
        (newdata[idx, sp$iv[i]] - sp$mean[i]) / sp$sd[i]
    pr <- predict(model_log_ratio[[fp]], newdata = scaled,
                  interval = "prediction", level = 0.95)
    pred$pred_signed[idx] <- expm1(pr[, "fit"])
    pred$pred_lwr[idx]    <- expm1(pr[, "lwr"])
    pred$pred_upr[idx]    <- expm1(pr[, "upr"])
  }

  # Invert to total expected richness: total = best_estimate / (1 + error).
  # Guard against 1 + error <= 0 (implies non-positive true richness).
  invert_total <- function(best_estimate, err) {
    out <- best_estimate / (1 + err)
    out[!is.finite(out) | (1 + err) <= 0] <- NA_real_
    out
  }
  res_pred$pred_signed_prop_error <- pred$pred_signed
  res_pred$total_expected_species <- invert_total(res_pred$best_estimate,
                                                  pred$pred_signed)
  # total decreases in signed error: lower total <- upper error, and vice versa.
  res_pred$total_expected_lwr <- invert_total(res_pred$best_estimate, pred$pred_upr)
  res_pred$total_expected_upr <- invert_total(res_pred$best_estimate, pred$pred_lwr)

  # --- Constrain interval bounds --------------------------------------------
  # (1) Nothing may fall below the OBSERVED richness of the sample: n_species,
  #     the number of species in the sample before any filtering. Applied to the
  #     estimate and both bounds after the cap in (2), the same rule and order as
  #     simulateScaledSpeciesRichness() uses for the empirical runs. (Until
  #     2026-12-24 the lower bound was floored at best_estimate instead, so the
  #     interval could never cover the truth when the surrogate overestimated.)
  # (2) Cap the upper bound at max(multiple x best_estimate,
  #     total_expected_species) (a liberal ceiling given behavior seen in other
  #     simulations). Divergent / NA upper bounds are treated as infinite and
  #     pulled down to the cap. Multiples: 6x for both (TRUE was 5x until
  #     2026-12-22; the FALSE multiple was chosen from
  #     an earlier simulation set as the smallest multiple keeping > 80% of
  #     runs' true richness inside the PI). The cap never falls below the
  #     predicted total itself: with a plain multiple cap, runs whose total
  #     exceeded it got an upper bound below their own estimate (11% of FALSE
  #     runs, 19% of TRUE runs in the 2026-12-18 results). On those results the
  #     max() rule raises baseline-truth PI coverage from 79.3% to 84.0%
  #     (FALSE) and 56.1% to 63.9% (TRUE, then at 5x). Same rule as
  #     extend_richness_from_sampling() in 2-ModellingAnimals (changed 2026-12-21).
  upr_cap_mult <- c("FALSE" = 6, "TRUE" = 6)
  for (fp in fp_levels) {
    cap_idx <- res_pred$fill_plants == fp
    upr_fp <- res_pred$total_expected_upr[cap_idx]
    upr_fp[is.na(upr_fp)] <- Inf
    upr_cap <- pmax(res_pred$best_estimate[cap_idx] * upr_cap_mult[[fp]],
                    res_pred$total_expected_species[cap_idx], na.rm = TRUE)
    res_pred$total_expected_upr[cap_idx] <- pmin(upr_fp, upr_cap)
  }
  # Observed-richness floor, see (1). An estimate that could not be computed
  # (1 + error <= 0) stays NA; its lower bound becomes observed richness.
  stopifnot(!anyNA(res_pred$n_species))
  res_pred$total_expected_species <- pmax(res_pred$total_expected_species, res_pred$n_species)
  res_pred$total_expected_lwr     <- pmax(res_pred$total_expected_lwr, res_pred$n_species, na.rm = TRUE)
  res_pred$total_expected_upr     <- pmax(res_pred$total_expected_upr, res_pred$n_species)

  n_bad <- sum(is.na(res_pred$total_expected_species))
  if (verbose && n_bad > 0)
    message("Flagged ", n_bad, " row(s) with 1 + error <= 0 (total set NA).")

  # Persist and log input parameters alongside results.
  out_cols <- c("scenario", "test", "fill_plants", "sampling_evenness",
                "best_estimate", "n_species", "trueSpeciesRichness", "prop_species",
                "chao2_completeness", "comp_median",
                "completeness_floor", "pred_signed_prop_error",
                "total_expected_species", "total_expected_lwr",
                "total_expected_upr", "input_file")
  out_cols <- intersect(out_cols, names(res_pred))
  fp_out <- file.path(results_folder, "p_total_expected_species.csv")
  write.csv(res_pred[, out_cols], fp_out, row.names = FALSE)
  if (verbose) message("Wrote ", nrow(res_pred), " predictions to ", fp_out)

  print(utils::head(res_pred[, out_cols], 10))

  # --- Recovery plot: predicted total vs comp_mean, faceted by fill_plants ---
  # Attach the constructed completeness stats for plotting.
  res_pred$comp_median <- comp$comp_median
  res_pred$comp_spread <- comp$comp_spread

  # All truths, as PROPORTIONAL error (estimate / true richness - 1). The truth
  # scenarios vary richness, so the runs share no reference in species; on the
  # proportional scale the truth is 0 for every run. (Until 2026-12-24 the plot
  # and stats were in species and used only runs at the baseline richness.) Same
  # y axis as the bird figure, 6-GroundTruthTesting/scripts/09_plotSpeciesRecovery.R.
  truth <- res_pred$trueSpeciesRichness
  res_pred$prop_err     <- res_pred$total_expected_species / truth - 1
  res_pred$prop_err_lwr <- res_pred$total_expected_lwr / truth - 1
  # An NA upper bound is unbounded above
  upr_eff <- res_pred$total_expected_upr
  upr_eff[is.na(upr_eff)] <- Inf
  res_pred$prop_err_upr <- upr_eff / truth - 1
  has_total <- is.finite(res_pred$prop_err)
  message("Recovery plot / success stats: ", sum(has_total), " of ", nrow(res_pred),
          " runs, ", length(unique(round(truth))), " true richness values; ",
          sum(!has_total), " runs without a total (1 + error <= 0) excluded.")

  # Points at the same comp_median overlap; jitter x slightly for visibility.
  pdat <- res_pred[has_total & is.finite(res_pred$comp_median), ]
  set.seed(4172)
  pdat$comp_median_j <- pdat$comp_median + runif(nrow(pdat), -0.02, 0.02)

  # Rolling accuracy along the completeness gradient: mean (solid) and median
  # (dotted) proportional error of the runs within +/- roll_half_width of each
  # completeness value (unjittered). Averaged on the proportional-error scale,
  # not the axis scale. The mean is sensitive to single runs with a very large
  # error, hence the median beside it. Windows with < roll_min_runs are not drawn.
  roll_half_width <- 0.05
  roll_min_runs   <- 10
  roll_at <- seq(floor(100 * min(pdat$comp_median)) / 100, 1, by = 0.01)
  rolling <- do.call(rbind, lapply(fp_levels, function(fp) {
    d <- pdat[pdat$fill_plants == fp, ]
    do.call(rbind, lapply(roll_at, function(x) {
      e <- d$prop_err[abs(d$comp_median - x) <= roll_half_width + 1e-9]
      if (length(e) < roll_min_runs) return(NULL)
      data.frame(fill_plants = fp, comp_median = x, n_runs = length(e),
                 statistic = c("Mean", "Median"),
                 prop_err = c(mean(e), stats::median(e)))
    }))
  }))
  rolling$statistic <- factor(rolling$statistic, levels = c("Mean", "Median"))
  write.csv(rolling, file.path(results_folder, "p_total_expected_rolling_accuracy.csv"),
            row.names = FALSE)

  # Linear from -1 to 1, logarithmic above 1
  y_trans  <- scales::trans_new("lin_log",
                                transform = function(y) ifelse(y > 1, 1 + log(pmax(y, 1)), y),
                                inverse   = function(t) ifelse(t > 1, exp(t - 1), t))
  y_breaks <- c(-1, -0.5, 0, 0.5, 1, 2, 5, 10, 20, 50, 100)

  recovery_plot <- ggplot(pdat, aes(comp_median_j, prop_err, color = comp_spread)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey30") +
    geom_linerange(aes(ymin = prop_err_lwr, ymax = prop_err_upr), alpha = 0.3) +
    geom_point(size = 1.5, alpha = 0.5) +
    geom_line(data = rolling, aes(comp_median, prop_err, linetype = statistic),
              inherit.aes = FALSE, color = "#D7301F", linewidth = 0.9) +
    scale_linetype_manual(values = c(Mean = "solid", Median = "11"),
                          name = paste0("Rolling error\n(\u00b1", roll_half_width, " completeness)")) +
    facet_wrap(~ fill_plants, labeller = label_both) +
    scale_y_continuous(trans = y_trans, breaks = y_breaks,
                       labels = function(b) format(b, trim = TRUE, drop0trailing = TRUE)) +
    scale_color_viridis_c(option = "cividis") +
    labs(x = "Median Chao1 cell completeness (jittered)",
         y = "Proportional error of the predicted total\n(estimate / true richness \u2212 1)",
         color = "comp_spread",
         title = "Recovery of total expected species (log-ratio model)",
         subtitle = paste0("Lines = 95% PI (lower \u2265 observed richness; ",
                           "upper capped at max(6\u00d7 best_estimate, total)); dashed = true richness.\n",
                           "All simulated truths (", format(round(min(truth)), big.mark = ","), " to ",
                           format(round(max(truth)), big.mark = ",", scientific = FALSE), " species). ",
                           if (any(!has_total)) paste0(sum(!has_total), " runs without an estimate left out. "),
                           "Axis linear from \u22121 to 1, logarithmic above.")) +
    theme_minimal(base_size = 11) +
    theme(plot.subtitle = element_text(size = 9.5))
  print(recovery_plot)

  # --- Success stats per fill_plants facet -----------------------------------
  # Coverage: % of runs whose true richness falls inside the 95% PI, and the two
  # ways of missing it. Errors are proportional, so all truths are pooled. These
  # are IN-SAMPLE (the models saw these runs); 10-AppraisePredictionBounds.R
  # repeats them on held-out designs and varies the bounds.
  success_stats <- do.call(rbind, lapply(fp_levels, function(fp) {
    d <- res_pred[has_total & res_pred$fill_plants == fp, ]
    if (!nrow(d)) return(NULL)
    data.frame(
      fill_plants            = fp,
      n_runs                 = nrow(d),
      n_without_total        = sum(!has_total & res_pred$fill_plants == fp),
      pct_true_in_PI         = 100 * mean(d$prop_err_lwr <= 0 & d$prop_err_upr >= 0),
      pct_true_below_PI      = 100 * mean(d$prop_err_lwr > 0),
      pct_true_above_PI      = 100 * mean(d$prop_err_upr < 0),
      median_prop_error      = stats::median(d$prop_err),
      median_abs_prop_error  = stats::median(abs(d$prop_err)),
      median_upr_lwr_ratio   = stats::median((d$prop_err_upr + 1) / (d$prop_err_lwr + 1))
    )
  }))
  print(success_stats, row.names = FALSE)
  write.csv(success_stats,
            file.path(results_folder, "p_total_expected_success_stats.csv"),
            row.names = FALSE)

  for (ext in c("svg", "png")) {
    ggsave(file.path(model_plot_dir, paste0("total_expected_species_recovery.", ext)),
           recovery_plot, width = 10.5, height = 6, dpi = 150)
  }
}


# =============================================================================
# SECTION 5: MODEL EXPORT ----

{
  # Model objects are LISTS keyed by fill_plants level ("FALSE"/"TRUE"), plus
  # the pooled model that carries the explicit H1 interaction term.
  saveRDS(model_final,      file.path(results_folder, "p_model_final.rds"))
  saveRDS(model_3var,       file.path(results_folder, "p_model_3var.rds"))
  saveRDS(model_ext,        file.path(results_folder, "p_model_extended.rds"))
  saveRDS(model_pooled_int, file.path(results_folder, "p_model_pooled_interaction.rds"))
  # Models for real data (Section 4e): DV = log_ratio_error = log(est / true). A new
  # file name, not p_model_signed.rds, so that code expecting the proportional
  # error cannot read these coefficients by mistake.
  saveRDS(model_log_ratio,  file.path(results_folder, "p_model_log_ratio.rds"))

  # Coefficient table (built in 3d; already tagged with fill_plants level)
  write.csv(coef_table,  file.path(results_folder, "p_model_coefficients.csv"),
            row.names = FALSE)

  # Scaling parameters (mean + sd per predictor used in predict_missing_prop),
  # one block per fill_plants level.
  scale_params <- do.call(rbind, lapply(fp_levels, function(fp)
    cbind(fill_plants = fp, scale_params_ext[[fp]])))
  write.csv(scale_params, file.path(results_folder, "p_model_scale_params.csv"),
            row.names = FALSE)

  # Training data with predictions and residuals from the FINAL model of each
  # level (floor-experiment rows with fill_plants = NA are not scored).
  df_analysis_pred <- do.call(rbind, lapply(fp_levels, function(fp) {
    d <- df_ext[[fp]]
    d$model_fill_plants     <- fp
    d[[paste0("pred_", primary_dv)]]  <- as.numeric(fitted(model_final[[fp]]))
    d[[paste0("resid_", primary_dv)]] <- as.numeric(residuals(model_final[[fp]]))
    d
  }))
  fwrite(df_analysis_pred, file.path(results_folder, "p_df_analysis_predictions.csv"))

  message("Section 5 export complete → ", results_folder)
}


# =============================================================================
# SECTION 6: NOTES AND CAVEATS ----
# =============================================================================
{
  # --- On the training data ---
  # • Model trained on simulated data; extrapolation to real amazonian animal
  #   data assumes the simulation parameter space spans the real dataset's properties.
  #   Before applying, verify that real-data IV values fall within the training range.
  #
  #
  # --- On applying the model to counts ---
  # • The model predicts log_ratio_error = log(estimate / true), not a species count.
  #   To convert a surrogate estimate to total expected richness (Section 4e):
  #     total_expected = surrogate_estimate / exp(predicted_log_ratio_error)
  #   Applied to real data by extend_richness_from_sampling() in
  #   2-ModellingAnimals/scripts/utils/SamplingExtensionModel.R.
  #
}
