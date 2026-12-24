warning("WARNING: SamplingExtensionModel.R and extend_richness_from_sampling() will fail unless fit_params == c(\"amplitude\", \"meanlog\",\"sdlog\" )
")

p_model<-readRDS(file.path(project_root, "5-SensitivityTesting", "results", "p_model_final.rds"))

testCoefficients<-readRDS(file.path(project_root, "5-SensitivityTesting", "results", "p_model_final.rds"))

source(file.path(project_root, "2-ModellingAnimals", "scripts", "utils", "computeCellStats.R"))
# =============================================================================
# extend_richness_from_sampling_predict()
# -----------------------------------------------------------------------------
# Ported from 5-SensitivityTesting/scripts/7-PredictiveModel.R (Section 4e).
# Predicts the error of a richness estimate from observable sampling
# characteristics, then converts it to a completed ("full") gamma richness
# (predictors + partialGamma in, completed richness out).
#   Response (since 2026-12-24): log_ratio_error = log(estimate / true), so
#   fullGamma = partialGamma / exp(log_ratio_error): always defined and positive.
#   Before, it was signed_prop_error = (estimate - true) / true, whose inversion
#   partialGamma / (1 + error) explodes as the predicted error nears -1. The
#   prediction is still RETURNED as signed_prop_error = exp(log ratio) - 1, so
#   reports and the scripts that parse them keep their meaning.
#
#   * Predictors are supplied in NATURAL units (not pre-scaled). The function
#     standardizes them internally using the training mean/sd from
#     p_model_scale_params.csv, so callers never z-score by hand.
#   * Returns completed richness (fullGamma) plus a lower/upper richness
#     interval derived from the model's prediction (or confidence) interval.
#   * Any predictor left NULL defaults to that predictor's training median for
#     the chosen fill_Plants level (mirrors the Section 4c worked examples). But
#     still, this shouldn't be run with anything NULL.
#
# Requires (loaded once below; paths are relative to the PROJECT ROOT, matching
# the p_model load at the top of this file):
#   5-SensitivityTesting/results/p_model_log_ratio.rds
#   5-SensitivityTesting/results/p_model_scale_params.csv
#   5-SensitivityTesting/results/p_df_analysis_predictions.csv  (extrapolation ranges;
#     used because pred_ranges is not exported by 7-PredictiveModel.R)
#
# NOTE: predictors are supplied in their raw, natural units. n_grid_cells is the
# only model predictor that was log-transformed during training
# (5-IDParamSens.2.R: df$n_grid_cells <- log(df$n_grid_cells)), so it is given
# here as a raw cell count and log()'d internally before scaling. All other
# predictors (comp_*, chao2_completeness, ratio_sdlog, delta_meanlog,
# sample_mean_range_size) enter the model untransformed. Inputs outside the
# training range are clamped to its bounds (with a warning), not extrapolated.
# =============================================================================

# Model predictors that were log-transformed in training (natural log).
.p_log_ivs <- c("n_grid_cells")

# PREDICTOR NAMES (2026-12-17). Models retrained from that date use
#   chao2_completeness : regional Chao2 completeness (grid cells as incidence units)
#   comp_median        : median per-cell completeness
# in place of prop_species and comp_mean. Which predictors are needed is read
# from p_model_scale_params.csv, so this function serves either vintage:
#   * a model that still lists prop_species is given chao2_completeness (the
#     value that was always passed in that slot on real data);
#   * a model that still lists comp_mean is given the comp_mean argument.
# A predictor the fitted model needs but the caller did not supply is filled
# with its training median AND reported in a warning.

.p_results_dir <- file.path(project_root, "5-SensitivityTesting", "results")
p_model_final  <- readRDS(file.path(.p_results_dir, "p_model_final.rds"))
# Log-ratio models (Section 4e): used for the completed-richness inversion.
p_model_log_ratio <- readRDS(file.path(.p_results_dir, "p_model_log_ratio.rds"))
# Guard: coefficients fitted to another response would be inverted wrongly
.p_response <- vapply(p_model_log_ratio, function(f) all.vars(stats::formula(f))[1], character(1))
if (!all(.p_response == "log_ratio_error")) {
  stop("p_model_log_ratio.rds holds models of '", paste(unique(.p_response), collapse = "', '"),
       "', expected 'log_ratio_error'. Rerun 5-SensitivityTesting/scripts/7-PredictiveModel.R.")
}
p_scale_params <- read.csv(file.path(.p_results_dir, "p_model_scale_params.csv"),
                           stringsAsFactors = FALSE)
p_train_data   <- as.data.frame(
  data.table::fread(file.path(.p_results_dir, "p_df_analysis_predictions.csv"))
)

extend_richness_from_sampling <- function(
    partialGamma,
    comp_spread            = NULL,
    comp_median            = NULL,
    chao2_completeness     = NULL,
    ratio_sdlog            = .amani_ratio_sdlog,
    n_grid_cells           = NULL,
    comp_sd                = NULL,
    sample_mean_range_size = NULL,
    delta_meanlog          = NULL,
    fill_Plants            = .amani_fill_plants,
    interval               = c("prediction", "confidence"),
    level                  = 0.95,
    # Legacy predictors, used only by models trained before 2026-12-17
    comp_mean              = NULL,
    prop_species           = NULL) {

  interval <- match.arg(interval)
  fp       <- if (isTRUE(fill_Plants)) "TRUE" else "FALSE"
  fit      <- p_model_log_ratio[[fp]]
  sp       <- p_scale_params[p_scale_params$fill_plants == fp, ]
  ext_ivs  <- sp$iv
  train_fp <- p_train_data[p_train_data$model_fill_plants == fp, ]

  # Supplied predictors in raw natural units; NULL -> training median for this level.
  supplied <- list(
    comp_spread = comp_spread, comp_median = comp_median,
    chao2_completeness = chao2_completeness,
    # Legacy names: prop_species was always fed Chao2 completeness on real data
    comp_mean = comp_mean,
    prop_species = if (is.null(prop_species)) chao2_completeness else prop_species,
    ratio_sdlog = ratio_sdlog, n_grid_cells = n_grid_cells, comp_sd = comp_sd,
    sample_mean_range_size = sample_mean_range_size, delta_meanlog = delta_meanlog
  )

  # Apply the training-time log transform to any supplied log-scale predictor so
  # it matches the model scale. Defaults pulled from train_fp below are already
  # stored on that scale, so they are left as-is.
  for (v in .p_log_ivs) {
    if (!is.null(supplied[[v]])) supplied[[v]] <- log(supplied[[v]])
  }

  # Allow vector inputs (e.g. several sites); recycle to a common length.
  n_row <- max(length(partialGamma),
               vapply(supplied, length, integer(1)))

  # Predictors the fitted model actually uses (stepAIC may have dropped some)
  model_ivs  <- sub("_s$", "", all.vars(stats::delete.response(stats::terms(fit))))
  missing_iv <- character(0)
  newdata <- data.frame(row.names = seq_len(n_row))
  for (v in ext_ivs) {
    val <- supplied[[v]]
    if (is.null(val)) {
      if (v %in% model_ivs) missing_iv <- c(missing_iv, v)
      val <- stats::median(train_fp[[v]], na.rm = TRUE)
    }
    newdata[[v]] <- rep_len(val, n_row)
  }

  if (length(missing_iv)) {
    warning("Sampling extension model: predictor(s) used by the fitted model were not ",
            "supplied and were set to their training median - ",
            paste(missing_iv, collapse = ", "), " (fill_Plants = ", fp, ").", call. = FALSE)
  }

  # Standardize with training mean/sd. A predictor outside the training range is
  # clamped to the nearest training bound instead of being extrapolated: the
  # linear fit is unvalidated beyond the range, so the prediction is held at its
  # boundary value. Applies to every dataset; clamped predictors are reported in
  # a warning and in the clamped_ivs column of the result.
  scaled  <- data.frame(row.names = seq_len(n_row))
  clamped_iv <- character(0)
  # Only predictors the fitted model uses (model_ivs, as defined above) are
  # reported, since clamping an unused predictor changes nothing.
  model_ivs  <- sub("_s$", "", all.vars(stats::delete.response(stats::terms(fit))))
  for (v in ext_ivs) {
    m  <- sp$mean[sp$iv == v]
    s  <- sp$sd[sp$iv == v]
    lo <- min(train_fp[[v]], na.rm = TRUE)
    hi <- max(train_fp[[v]], na.rm = TRUE)
    out_of_range <- !is.na(newdata[[v]]) & (newdata[[v]] < lo | newdata[[v]] > hi)
    if (any(out_of_range)) {
      if (v %in% model_ivs) {
        clamped_iv <- c(clamped_iv, sprintf(
          "%s: %s -> [%s, %s]", v,
          paste(signif(unique(newdata[[v]][out_of_range]), 4), collapse = ", "),
          signif(lo, 4), signif(hi, 4)
        ))
      }
      newdata[[v]] <- pmin(pmax(newdata[[v]], lo), hi)
    }
    # newdata[[v]] now holds the (possibly clamped) value used for scaling
    scaled[[paste0(v, "_s")]] <- (newdata[[v]] - m) / s
  }
  if (length(clamped_iv))
    warning("Sampling extension model: predictor(s) outside the training range ",
            "were clamped to its bounds (model scale; n_grid_cells is log) - ",
            paste(clamped_iv, collapse = "; "),
            " (fill_Plants = ", fp, ").", call. = FALSE)

  pr <- predict(fit, newdata = scaled, interval = interval, level = level)

  # Convert the predicted log ratio r = log(estimate / true) to a completed
  # richness: fullGamma = partialGamma / exp(r) (Section 4e of
  # 7-PredictiveModel.R). Negative r -> underestimate (fullGamma > partialGamma);
  # positive -> overestimate. exp(r) > 0, so the result always exists.
  pg      <- rep_len(partialGamma, n_row)
  to_full <- function(r) {
    out <- pg / exp(r)
    out[!is.finite(out)] <- NA_real_
    out
  }
  full_fit <- to_full(pr[, "fit"])
  # fullGamma decreases in r, so the upper error bound gives the lower richness
  # bound and vice versa.
  full_lwr <- to_full(pr[, "upr"])
  full_upr <- to_full(pr[, "lwr"])

  # --- Constrain interval bounds ----------------------------------------------
  # (1) The bounds are NOT floored at partialGamma here. The model can
  #     predict that the surrogate OVERestimates (fullGamma < partialGamma), so
  #     a partialGamma floor put the best estimate below its own lower bound.
  #     The caller (simulateScaledSpeciesRichness) floors the estimate and both
  #     bounds at observed richness instead (changed 2026-12-18).
  # (2) Cap the upper bound at max(multiple x partialGamma, fullGamma): 6x for
  #     both fill_Plants settings (TRUE was 5x until 2026-12-22), the multiples
  #     used in the simulations (Section 4f of 7-PredictiveModel.R). The cap never falls below the best
  #     estimate, so an estimate above the multiple keeps an upper bound equal
  #     to itself instead of one below it (changed 2026-12-21; in the
  #     simulations this raised FALSE interval coverage from 79.3% to 84.0%).
  #     Divergent / NA upper bounds are treated as infinite first, so they take
  #     the cap.
  upr_cap_mult <- c("FALSE" = 6, "TRUE" = 6)[[fp]]
  upr_cap      <- pmax(pg * upr_cap_mult, full_fit, na.rm = TRUE)
  upr_capped   <- full_upr
  upr_capped[is.na(upr_capped)] <- Inf
  full_upr <- pmin(upr_capped, upr_cap)

  data.frame(
    fill_Plants       = fp,
    partialGamma      = pg,
    signed_prop_error = round(expm1(pr[, "fit"]), 4),   # exp(log ratio) - 1
    log_ratio_error   = round(pr[, "fit"], 4),
    fullGamma         = full_fit,
    fullGamma_lwr     = full_lwr,   # lower richness bound (not floored; caller floors at observed richness)
    fullGamma_upr     = full_upr,   # upper richness bound (<= max(6x pg, fullGamma))
    # model predictors clamped to the training range ("" if none)
    clamped_ivs       = paste(clamped_iv, collapse = "; "),
    stringsAsFactors  = FALSE
  )
}


