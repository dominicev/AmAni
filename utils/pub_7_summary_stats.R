# utils/pub_7_summary_stats.R — Publication summary statistics (text file)
#
#   pub_summary_stats()        compute the tables below from collect_pub_data()
#   write_pub_summary_stats()  print them and write them to a text file
#
# 1. Observed vs predicted richness: species known before filtering
#    (pre_species) against predicted gamma richness, as the best estimate
#    (`value_col`, the lower bound) and the maximum (`max_col`, the upper
#    bound), for the Figure 2 organism set (gamma_treemap_organisms(),
#    Hymenoptera from the parasitoid ratio when PUB_SETTINGS$hymenoptera_ratios
#    is set, so nested datasets aren't double counted). Overall, by taxon
#    group, by organism.
# 2. IUCN composition: % of species predicted in each IUCN category, arthropods
#    vs vertebrates and by organism. Counts are the mean across the spatial
#    models for the headline scenario (.iucn_pooled_counts(), the same
#    numbers as Figure 3c), rescaled to the predicted richness in `value_col`,
#    for the Figure 3 organism set. In ratio mode
#    "Other Hymenoptera" is the Other_hymenoptera dataset's counts multiplied by
#    Other Hymenoptera / Other_hymenoptera richness (`value_col`).

pub_summary_stats <- function(pub, value_col = "gamma_lower", max_col = "gamma_upper",
                              hymenoptera_ratios = PUB_SETTINGS$hymenoptera_ratios,
                              dedupe_hymenoptera = TRUE) {
  group_lab <- function(g) dplyr::if_else(g == "Vertebrates", "Vertebrates", "Arthropods")

  # --- 1. Observed (pre-filter) vs predicted ------------------------------------
  pub_r <- if (is.null(hymenoptera_ratios)) pub else
    apply_hymenoptera_ratios(pub, hymenoptera_ratios, value_col,
                             range_cols = unique(c(value_col, max_col)))
  orgs <- gamma_treemap_organisms(pub_r, value_col = value_col)$organism

  rich <- pub_r$summary |>
    dplyr::filter(organism %in% orgs) |>
    dplyr::left_join(dplyr::distinct(pub_r$organisms, organism, taxon_group),
                     by = "organism") |>
    dplyr::transmute(group = group_lab(taxon_group), organism,
                     observed = pre_species,
                     pred_best = round(.data[[value_col]]),
                     pred_max  = round(.data[[max_col]]))

  # % of predicted species already known, and predicted / observed, against
  # the best (lower-bound) estimate and the maximum
  ratio_cols <- function(d) dplyr::mutate(d,
    pct_known_best = round(100 * observed / pred_best, 1),
    pct_known_max  = round(100 * observed / pred_max, 1),
    pred_obs_best  = round(pred_best / observed, 2),
    pred_obs_max   = round(pred_max / observed, 2))
  sum_cols <- function(d, ...) dplyr::summarise(d,
    n_organisms = dplyr::n(), observed = sum(observed),
    pred_best = sum(pred_best), pred_max = sum(pred_max), .by = c(...))

  richness_by_org <- rich |>
    ratio_cols() |>
    dplyr::arrange(group, dplyr::desc(pred_best))
  # Totals use only organisms with all three numbers, so ratios are like-for-like
  rich_ok <- dplyr::filter(rich, !is.na(observed), !is.na(pred_best), !is.na(pred_max))
  richness_by_group <- ratio_cols(sum_cols(rich_ok, group))
  richness_total <- ratio_cols(sum_cols(rich_ok))

  # --- 2. IUCN composition ---------------------------------------------------------
  cats <- c("NT/LC", "VU", "EN", "CR", "Extinct")
  iucn_org <- .iucn_pooled_counts(pub_r, value_col, by = "organism") |>
    dplyr::rename(`NT/LC` = NT, Extinct = Ext) |>
    dplyr::left_join(dplyr::distinct(pub_r$organisms, organism, taxon_group),
                     by = "organism") |>
    dplyr::mutate(group = group_lab(taxon_group), .before = 1) |>
    dplyr::select(group, organism, dplyr::all_of(cats))

  # Ants and bees are nested in the Hymenoptera dataset; drop them from the
  # pooled totals so their species aren't counted twice
  nested <- if (dedupe_hymenoptera && "Hymenoptera" %in% iucn_org$organism)
    intersect(HYMENOPTERA_PARTS, iucn_org$organism) else character(0)

  pct_long <- function(d, ...) d |>
    tidyr::pivot_longer(dplyr::all_of(cats), names_to = "category", values_to = "n") |>
    dplyr::summarise(n = sum(n), .by = c(..., category)) |>
    dplyr::mutate(pct = 100 * n / sum(n), .by = c(...))
  to_wide <- function(d, ...) d |>
    dplyr::mutate(pct = round(pct, 3)) |>
    tidyr::pivot_wider(id_cols = c(...), names_from = category, values_from = pct)

  iucn_group_long <- pct_long(dplyr::filter(iucn_org, !organism %in% nested), group)
  iucn_by_group <- iucn_org |>
    dplyr::filter(!organism %in% nested) |>
    dplyr::mutate(total = rowSums(dplyr::across(dplyr::all_of(cats)))) |>
    dplyr::summarise(n_organisms = dplyr::n(), pooled_count = round(sum(total)),
                     .by = group) |>
    dplyr::left_join(to_wide(iucn_group_long, group), by = "group")
  iucn_by_org <- iucn_org |>
    dplyr::mutate(total = rowSums(dplyr::across(dplyr::all_of(cats)))) |>
    dplyr::select(group, organism, pooled_count = total) |>
    dplyr::mutate(pooled_count = round(pooled_count)) |>
    dplyr::left_join(to_wide(pct_long(iucn_org, group, organism), group, organism),
                     by = c("group", "organism")) |>
    dplyr::arrange(group, dplyr::desc(pooled_count))

  list(value_col = value_col,
       max_col = max_col,
       richness_total = richness_total,
       richness_by_group = richness_by_group,
       richness_by_organism = richness_by_org,
       richness_excluded = setdiff(rich$organism, rich_ok$organism),
       iucn_by_group = iucn_by_group,
       iucn_by_organism = iucn_by_org,
       iucn_nested_excluded = nested,
       iucn_missing = setdiff(fig3_organisms(pub_r, value_col), iucn_org$organism),
       hymenoptera_scale = pub_r$hymenoptera_scale,
       hymenoptera_source = pub_r$hymenoptera_source)
}

write_pub_summary_stats <- function(pub, value_col = "gamma_lower",
                                    max_col = "gamma_upper",
                                    file = file.path(PUB_SETTINGS$output_dir,
                                                     PUB_SETTINGS$results_dir,
                                                     "summary_stats.txt"),
                                    ...) {
  s <- pub_summary_stats(pub, value_col = value_col, max_col = max_col, ...)
  # Wide enough that tables never wrap onto continuation lines
  tbl <- function(d) {
    op <- options(width = 10000)
    on.exit(options(op))
    utils::capture.output(print(as.data.frame(d), row.names = FALSE))
  }
  note <- function(x) if (length(x)) paste(x, collapse = ", ") else "none"

  out <- c(
    "AmAni publication summary statistics",
    paste("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M")),
    "",
    "1. OBSERVED vs PREDICTED SPECIES RICHNESS (Figure 2 organism set)",
    "   observed  = species recorded before cell filtering (pre_species)",
    paste0("   pred_best = best estimate (", value_col, ")"),
    paste0("   pred_max  = maximum estimate (", max_col, ")"),
    "   pct_known_* = 100 * observed / predicted; pred_obs_* = predicted / observed",
    paste("   Excluded from totals (missing a value):", note(s$richness_excluded)),
    "",
    "Total:", tbl(s$richness_total), "",
    "By taxon group:", tbl(s$richness_by_group), "",
    "By organism:", tbl(s$richness_by_organism), "",
    "2. IUCN CATEGORY COMPOSITION OF PREDICTED SPECIES (%)",
    paste0("   Mean IUCN counts across the spatial models, ", PUB_SETTINGS$headline$scenario, " scenario"),
    paste0("   (same as Figure 3c; Figure 3 organism set), rescaled to predicted richness (", value_col, ")."),
    "   pooled_count is the predicted richness and the",
    "   denominator of the row's percentages. CR excludes Extinct (100% range loss).",
    paste("   Excluded from group totals (nested in Hymenoptera):", note(s$iucn_nested_excluded)),
    paste("   No IUCN data:", note(s$iucn_missing)),
    if (!is.null(s$hymenoptera_scale) && !is.na(s$hymenoptera_scale)) paste0(
      "   Other Hymenoptera = ", s$hymenoptera_source, " dataset counts x ",
      round(s$hymenoptera_scale, 3), " (Other Hymenoptera / ",
      s$hymenoptera_source, " ", value_col, ")"),
    "",
    "Arthropods vs vertebrates:", tbl(s$iucn_by_group), "",
    "By organism:", tbl(s$iucn_by_organism)
  )

  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  writeLines(out, file)
  writeLines(out)
  message("Summary statistics written to ", normalizePath(file))
  invisible(s)
}
