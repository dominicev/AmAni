# balanceSamples.R — equal numbers of samples across the x axis of a panel
#
# Shared by the accuracy figures: 8-PlotSignificantEffects.R,
# 9-PlotParameterEffects.R (simulations) and, through gt_plot_helpers.R, the bird
# figures of 6-GroundTruthTesting (07, 08).
#
# Why: most simulation tests hold everything but one factor at the baseline, so
# pooled samples pile up at the baseline value of every measured characteristic
# (e.g. 186 of 295 samples in the top fifth of mean Chao1 completeness). The fits
# and tests are then driven by that one group.
#
# How: the x axis is cut into groups (treatment levels, or n_bins equal-width
# bins of a measured variable) and every group is reduced to the same quota:
#   levels  the smallest group, but at least min_n (without strata)
#   bins    the smallest bin, but at least min_share of the samples (and min_n),
#           so that one nearly empty bin does not empty the others. Bins with
#           fewer samples than the quota keep all they have.
# With strata, the quota is set per stratum (the smallest count over the groups),
# so every group also holds the same mix of designs.
#
# Which samples stay: the most representative ones of each group, by k-medoids
# (cluster::pam) on the sample characteristics. The k medoids are the k real
# samples that best stand for the whole group: near-duplicates (replicates) are
# represented once and the group's spread is kept. The estimation error is never
# used, so the choice cannot favour accurate or inaccurate runs. Deterministic.

#' k most representative rows of a group (k-medoids)
#'
#' @param dd data.table, one row per unit.
#' @param k Integer. Number to keep.
#' @param features Character. Numeric columns describing the samples.
#' @return Integer row indices of dd.
representative_rows <- function(dd, k, features) {
  if (k >= nrow(dd)) return(seq_len(nrow(dd)))
  if (k < 1) return(integer(0))
  m <- vapply(features, function(v) as.numeric(dd[[v]]), numeric(nrow(dd)))
  m <- matrix(m, nrow = nrow(dd))
  for (j in seq_len(ncol(m))) {
    miss <- !is.finite(m[, j])
    m[miss, j] <- if (all(miss)) 0 else median(m[!miss, j])
  }
  s <- apply(m, 2, sd)
  m <- m[, s > 1e-9, drop = FALSE]
  if (!ncol(m)) return(seq_len(k))                       # identical samples
  sort(cluster::pam(scale(m), k = k)$id.med)
}

#' Balance the samples of one panel over its x axis
#'
#' The unit is the sample (all its fill_plants rows stay together, so both models
#' see the same samples) when x is the same in all rows of a sample. Where x differs
#' between the fill levels (fit outcomes), each level is balanced on its own runs.
#'
#' @param dd Panel data: x, fill_plants, id_col and the feature columns.
#' @param id_col Character. Sample id column.
#' @param features Character. Sample characteristics used to pick the samples.
#' @param by "level" (groups = values of x) or "bin" (equal-width bins of x).
#' @param strata Character or NULL. Column whose mix is kept equal over the
#'   groups (by = "level" only).
#' @param n_bins,min_share,min_n Bin settings, see top of file.
#' @param label Character. Panel name for messages.
#' @param verbose Logical. Default TRUE.
#' @return dd with fewer rows. Attribute "balance": group, units before and after.
balance_panel <- function(dd, id_col, features, by = c("bin", "level"), strata = NULL,
                          n_bins = 5, min_share = 0.05, min_n = 5, label = "", verbose = TRUE) {
  by <- match.arg(by)
  dd <- copy(dd)[!is.na(x)]
  dd[, unit_id := get(id_col)]
  by_run <- is.null(strata) && dd[, uniqueN(x), by = unit_id][, any(V1 > 1)]
  if (by_run) dd[, unit_id := as.character(.I)]
  dd[, fill_key := fifelse(is.na(fill_plants), "NA", as.character(fill_plants))]
  if (by_run && uniqueN(dd$fill_key) > 1) {
    # the fill levels are separate models with their own x values: balance each
    parts <- lapply(split(dd, by = "fill_key"), function(d) {
      fp <- d$fill_key[1]
      out <- balance_panel(d[, c("unit_id", "fill_key") := NULL], id_col, features, by, strata, n_bins,
                           min_share, min_n, paste(label, fp), verbose)
      list(dd = out, balance = copy(attr(out, "balance"))[, fill_plants := fp])
    })
    out <- rbindlist(lapply(parts, `[[`, "dd"))
    setattr(out, "balance", rbindlist(lapply(parts, `[[`, "balance")))
    return(out[])
  }
  dd[, balance_group := if (by == "bin") cut(as.numeric(x), n_bins, include.lowest = TRUE, dig.lab = 3) else
    factor(if (is.numeric(x)) round(x, 2) else x)]
  dd[, balance_stratum := if (is.null(strata)) "all" else as.character(get(strata))]
  dd[, balance_group := droplevels(balance_group)]
  # one row per unit (and group: a sample run at several levels is one unit in each)
  units <- unique(dd, by = c("unit_id", "balance_group"))
  units[, x_num := as.numeric(x)]
  counts <- units[, table(balance_stratum, balance_group)]
  if (by == "level") {
    quota <- apply(counts, 1, min)
    if (is.null(strata)) quota <- pmax(quota, min_n)      # too few to balance: leave tiny levels alone
  } else {
    if (!is.null(strata)) stop("strata need by = \"level\"")
    quota <- c(all = max(min(counts), ceiling(min_share * nrow(units)), min_n))
  }
  keep <- units[, {
    k <- quota[[balance_stratum[1]]]
    i <- representative_rows(.SD, k, c("x_num", features))
    .(unit_id = unit_id[i])
  }, by = .(balance_group, balance_stratum), .SDcols = c("x_num", features)]
  out <- dd[keep[, .(balance_group, unit_id)], on = .(balance_group, unit_id), nomatch = NULL]
  if (!nrow(out)) stop("balance_panel(", label, "): no sample left; a stratum is missing from some level.")
  bal <- data.table(balance_by = by, fill_plants = if (uniqueN(dd$fill_key) > 1) "both" else dd$fill_key[1], unit = if (by_run) "run" else "sample", group = colnames(counts),
                    n_before = as.integer(colSums(counts)),
                    n_after = as.integer(table(unique(out, by = c("unit_id", "balance_group"))$balance_group)[colnames(counts)]))
  if (verbose) message(sprintf("    [balance] %-18s %s -> %s", label, paste(bal$n_before, collapse = " / "),
                               paste(bal$n_after, collapse = " / ")))
  out[, c("unit_id", "fill_key", "balance_group", "balance_stratum") := NULL]
  setattr(out, "balance", bal)
  out[]
}

#' Balance every panel of a figure
#'
#' @param specs Named list of panel specs (dd, type, ...); note panels are skipped.
#' @param rules Named list: arguments of balance_panel() per panel (by, strata).
#'   Panels without a rule are binned if numeric, levelled if categorical.
#' @param id_col,features See balance_panel().
#' @param verbose Logical. Default TRUE.
#' @return specs with balanced dd.
balance_specs <- function(specs, rules, id_col, features, verbose = TRUE) {
  for (k in names(specs)) {
    if (is.null(specs[[k]]$dd)) next
    rule <- rules[[k]]
    if (is.null(rule)) rule <- list(by = if (specs[[k]]$type == "cat") "level" else "bin")
    specs[[k]]$dd <- do.call(balance_panel, c(list(dd = specs[[k]]$dd, id_col = id_col, features = features,
                                                   label = k, verbose = verbose), rule))
  }
  specs
}

#' Group sizes before and after balancing, for a results table
#' @param specs Output of balance_specs().
#' @return data.table: panel, balance_by, unit, group, n_before, n_after.
balance_table <- function(specs) {
  rbindlist(lapply(names(specs), function(k) {
    b <- attr(specs[[k]]$dd, "balance")
    if (is.null(b)) NULL else cbind(panel = k, b)
  }))
}
