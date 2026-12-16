# fitLognormalExtent.R
# Staged fitting of the log-normal spatial-extent curve
#     n(x) = a * dlnorm(x, meanlog, sdlog)
# to a range-size frequency table (x = number of grid cells, y = number of
# species occupying that many cells).
#
# The model and least-squares criterion are the same as before. What changed:
#   * nlsLM (Levenberg-Marquardt) with box constraints is used for both the
#     plant and the animal fit.
#   * A fit only counts as successful if it converged AND no shape parameter
#     ended on a bound. A parameter on a bound is set by the bound, not the data.
#   * When the 3-parameter fit fails, a 2-parameter fit is tried with one shape
#     parameter held fixed, before giving up on the shape altogether.
#   * The stage actually used is returned so it can be reported.
#
# Tuning constants (arguments of fit_lognormal_extent):
#   sdlog_bounds   = c(0.1, 5)  User-chosen upper limit. With sdlog this large the curve is close to a power law
#                               over any realistic range of cell counts and
#                               meanlog is no longer identifiable.
#   meanlog_bounds = c(-4, log(max(x)) + 1)
#   bound_tol      = 1e-3       Relative distance that counts as "on a bound".

# Species-weighted moments of log(range size)
lognormal_extent_moments <- function(x, y) {
  w  <- y / sum(y)
  ml <- sum(w * log(x))
  list(meanlog = ml, sdlog = sqrt(sum(w * (log(x) - ml)^2)))
}

# Curve values for a fit returned by the functions below
predict_lognormal_extent <- function(fit, x) {
  fit$a * stats::dlnorm(x, fit$meanlog, fit$sdlog)
}

# One bounded nlsLM fit. `fixed` is a named list holding meanlog and/or sdlog
# at fixed values; `starts` is an optional list of list(meanlog =, sdlog =)
# starting points tried in order (the data moments are always tried first).
# Returns list(ok, a, meanlog, sdlog, reason).
fit_lognormal_extent <- function(x, y, fixed = list(), starts = list(),
                                 meanlog_bounds = c(-4, log(max(x)) + 1),
                                 sdlog_bounds = c(0.1, 5),
                                 maxiter = 200, bound_tol = 1e-3) {
  bounds <- list(meanlog = meanlog_bounds, sdlog = sdlog_bounds)
  # Keep starting values strictly inside the box
  clamp <- function(v, b) min(max(v, b[1] + 0.05 * diff(b)), b[2] - 0.05 * diff(b))
  free  <- setdiff(c("meanlog", "sdlog"), names(fixed))
  ls_amplitude <- function(ml, sd) {
    d <- stats::dlnorm(x, ml, sd)
    a <- sum(y * d) / sum(d^2)
    if (is.finite(a) && a > 0) a else max(y)
  }

  # Both shape parameters fixed: amplitude has a closed-form least-squares value
  if (length(free) == 0) {
    return(list(ok = TRUE, a = ls_amplitude(fixed$meanlog, fixed$sdlog),
                meanlog = fixed$meanlog, sdlog = fixed$sdlog, reason = "converged"))
  }

  starts <- c(list(lognormal_extent_moments(x, y)), starts)
  ml_term <- if ("meanlog" %in% free) quote(meanlog) else fixed$meanlog
  sd_term <- if ("sdlog"   %in% free) quote(sdlog)   else fixed$sdlog
  fml <- stats::as.formula(bquote(y ~ a * dlnorm(x, .(ml_term), .(sd_term))),
                           env = environment())

  reason <- "no fit attempted"
  for (s in starts) {
    shape <- list(
      meanlog = if ("meanlog" %in% free) clamp(s$meanlog, meanlog_bounds) else fixed$meanlog,
      sdlog   = if ("sdlog"   %in% free) clamp(s$sdlog,   sdlog_bounds)   else fixed$sdlog
    )
    start <- c(list(a = ls_amplitude(shape$meanlog, shape$sdlog)), shape[free])
    lower <- c(a = 0,   meanlog = meanlog_bounds[1], sdlog = sdlog_bounds[1])[names(start)]
    upper <- c(a = Inf, meanlog = meanlog_bounds[2], sdlog = sdlog_bounds[2])[names(start)]

    fit <- tryCatch(
      suppressWarnings(minpack.lm::nlsLM(
        fml, start = start, lower = lower, upper = upper,
        control = minpack.lm::nls.lm.control(maxiter = maxiter)
      )),
      error = function(e) conditionMessage(e)
    )
    if (is.character(fit)) { reason <- paste0("error: ", fit); next }

    est <- stats::coef(fit)
    on_bound <- vapply(free, function(p) {
      any(abs(est[[p]] - bounds[[p]]) < bound_tol * pmax(1, abs(bounds[[p]])))
    }, logical(1))

    if (!isTRUE(fit$convInfo$isConv)) {
      reason <- "did not converge"
    } else if (any(!is.finite(est))) {
      reason <- "non-finite estimate"
    } else if (any(on_bound)) {
      reason <- paste0(paste(free[on_bound], collapse = " and "), " on a bound")
    } else {
      return(list(ok = TRUE, a = est[["a"]],
                  meanlog = if ("meanlog" %in% free) est[["meanlog"]] else fixed$meanlog,
                  sdlog   = if ("sdlog"   %in% free) est[["sdlog"]]   else fixed$sdlog,
                  reason = "converged"))
    }
  }
  list(ok = FALSE, a = NA_real_, meanlog = NA_real_, sdlog = NA_real_, reason = reason)
}

# Plant fit. Stages:
#   3  amplitude, meanlog and sdlog estimated
#   2  sdlog fixed at its moment estimate; amplitude and meanlog estimated
#   1  meanlog and sdlog fixed at their moment estimates; amplitude estimated
# Returns list(a, meanlog, sdlog, stage, status).
fit_plant_extent_staged <- function(x, y, ...) {
  mom   <- lognormal_extent_moments(x, y)
  probe <- formals(fit_lognormal_extent)
  args  <- list(...)
  sd_b  <- if (!is.null(args$sdlog_bounds)) args$sdlog_bounds else eval(probe$sdlog_bounds)
  ml_b  <- if (!is.null(args$meanlog_bounds)) args$meanlog_bounds else c(-4, log(max(x)) + 1)
  sd_fix <- min(max(mom$sdlog, sd_b[1]), sd_b[2])
  ml_fix <- min(max(mom$meanlog, ml_b[1]), ml_b[2])

  s3 <- fit_lognormal_extent(x, y, ...)
  if (s3$ok) {
    return(c(s3[c("a", "meanlog", "sdlog")], list(
      stage = 3L, status = "3-parameter fit [amplitude, meanlog and sdlog estimated]")))
  }
  s2 <- fit_lognormal_extent(x, y, fixed = list(sdlog = sd_fix), ...)
  if (s2$ok) {
    return(c(s2[c("a", "meanlog", "sdlog")], list(
      stage = 2L, status = paste0(
        "2-parameter fallback [sdlog fixed at its moment estimate; 3-parameter fit failed - ",
        s3$reason, "]"))))
  }
  s1 <- fit_lognormal_extent(x, y, fixed = list(meanlog = ml_fix, sdlog = sd_fix), ...)
  c(s1[c("a", "meanlog", "sdlog")], list(
    stage = 1L, status = paste0(
      "1-parameter fallback [meanlog and sdlog fixed at their moment estimates; 3-parameter fit failed - ",
      s3$reason, "; 2-parameter fit failed - ", s2$reason, "]")))
}

# Animal fit, relative to a plant fit from fit_plant_extent_staged(). Stages:
#   3  amplitude, meanlog and sdlog estimated (needs a stage-3 plant fit)
#   2  one shape parameter fixed at the plant value, the other estimated
#   1  amplitude only: plant shape used unchanged
# `fit_params` is the user's request; parameters not requested stay at the
# plant value whatever the stage. Returns delta_meanlog, ratio_sdlog, the
# stage, and a status for each shape parameter:
#   "active"                       estimated from the animal data
#   "off"                          not requested
#   "fallback - ..."               requested but not estimated
fit_animal_extent_staged <- function(x, y, plant, fit_params, ...) {
  want_ml <- "meanlog" %in% fit_params
  want_sd <- "sdlog"   %in% fit_params
  out <- list(stage = 1L, meanlog = NA_real_, sdlog = NA_real_,
              delta_meanlog = 0, ratio_sdlog = 1,
              status_meanlog = if (want_ml) "fallback - not estimable, plant value used" else "off",
              status_sdlog   = if (want_sd) "fallback - not estimable, plant value used" else "off")

  if (!want_ml && !want_sd) {
    out$status <- "amplitude only [no shape parameters requested]"
    return(out)
  }
  if (plant$stage == 1L) {
    out$status <- "amplitude only [plant shape could not be estimated, so there is nothing to compare against]"
    return(out)
  }
  plant_start <- list(list(meanlog = plant$meanlog, sdlog = plant$sdlog))
  reasons <- character(0)

  # Stage 3: all three parameters, only meaningful against a stage-3 plant fit
  if (plant$stage == 3L) {
    s3 <- fit_lognormal_extent(x, y, starts = plant_start, ...)
    if (s3$ok) {
      out$stage <- 3L; out$meanlog <- s3$meanlog; out$sdlog <- s3$sdlog
      if (want_ml) { out$delta_meanlog <- s3$meanlog - plant$meanlog; out$status_meanlog <- "active" }
      if (want_sd) { out$ratio_sdlog   <- s3$sdlog / plant$sdlog;     out$status_sdlog   <- "active" }
      out$status <- "3-parameter fit [amplitude, meanlog and sdlog estimated]"
      return(out)
    }
    reasons <- c(reasons, paste0("3-parameter fit failed - ", s3$reason))
  } else {
    reasons <- c(reasons, "3-parameter fit skipped - plant sdlog was itself fixed")
  }

  # Stage 2a: sdlog fixed at the plant value, meanlog estimated
  if (want_ml) {
    s2 <- fit_lognormal_extent(x, y, fixed = list(sdlog = plant$sdlog), starts = plant_start, ...)
    if (s2$ok) {
      out$stage <- 2L; out$meanlog <- s2$meanlog; out$sdlog <- plant$sdlog
      out$delta_meanlog <- s2$meanlog - plant$meanlog; out$status_meanlog <- "active"
      if (want_sd) out$status_sdlog <- "fallback - fixed at plant value"
      out$status <- paste0("2-parameter fallback [sdlog fixed at plant value, meanlog estimated; ",
                           paste(reasons, collapse = "; "), "]")
      return(out)
    }
    reasons <- c(reasons, paste0("2-parameter fit with sdlog fixed failed - ", s2$reason))
  }

  # Stage 2b: only sdlog was requested, so fix meanlog at the plant value
  if (want_sd && !want_ml && plant$stage == 3L) {
    s2 <- fit_lognormal_extent(x, y, fixed = list(meanlog = plant$meanlog), starts = plant_start, ...)
    if (s2$ok) {
      out$stage <- 2L; out$meanlog <- plant$meanlog; out$sdlog <- s2$sdlog
      out$ratio_sdlog <- s2$sdlog / plant$sdlog; out$status_sdlog <- "active"
      out$status <- paste0("2-parameter fallback [meanlog fixed at plant value, sdlog estimated; ",
                           paste(reasons, collapse = "; "), "]")
      return(out)
    }
    reasons <- c(reasons, paste0("2-parameter fit with meanlog fixed failed - ", s2$reason))
  }

  out$status <- paste0("amplitude only [", paste(reasons, collapse = "; "), "]")
  out
}
