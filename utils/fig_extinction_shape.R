# utils/fig_extinction_shape.R — % of species extinct vs the animal/plant
# range-size distribution shift (delta_meanlog, ratio_sdlog), across organisms.
# Called from summarize_all() (section 7); sourced by AmAni.summarize.R.
#
# For each organism it reads:
#   animal_model/gamma_richnessfromSPRICH*.txt (newest)  delta_meanlog, ratio_sdlog
#     and whether each was estimated ("active") or fixed at the plant value
#     ("fallback"/"off"); reports without that status (old format) are skipped
#   extinction_model/summary_all_models.csv               species lost per model/scenario
#   extinction_model/neutral_species_extinction_status.csv  one row per simulated
#     species, so its row count is the % denominator
#
# Draws one row per extinction model (Neutral, Shifted, Clustered) for one
# frequency scenario (default FreqCalibrated): median % lost with the IQR, filled
# points for estimated values and hollow for fixed ones. Spearman rho uses
# estimated values only, with and without the bird groups. Writes PDF + PNG and
# the plotted data as CSV to summary_dir.

collect_extinction_shape_data <- function(organisms, output_dir) {
  purrr::map_dfr(organisms, function(org) {
    am <- file.path(output_dir, org, "animal_model")
    em <- file.path(output_dir, org, "extinction_model")
    gfiles <- list.files(am, pattern = "^gamma_richnessfromSPRICH.*\\.txt$", full.names = TRUE)
    sfile <- file.path(em, "summary_all_models.csv")
    stfile <- file.path(em, "neutral_species_extinction_status.csv")
    if (length(gfiles) == 0 || !file.exists(sfile) || !file.exists(stfile)) return(NULL)
    txt <- readLines(gfiles[which.max(file.mtime(gfiles))], warn = FALSE)
    grab <- function(par) {
      m <- regmatches(txt, regexec(paste0("^", par, ":\\s+(-?[0-9.]+)\\s*\\((\\w+)"), txt))
      m <- m[lengths(m) == 3]
      if (length(m) == 0) return(c(NA, NA))
      c(m[[1]][2], tolower(m[[1]][3]))
    }
    dm <- grab("delta_meanlog"); rs <- grab("ratio_sdlog")
    if (is.na(dm[1]) || is.na(rs[1])) return(NULL)   # old-format report: no fit status
    n_species <- length(readLines(stfile, warn = FALSE)) - 1L
    read.csv(sfile) |>
      dplyr::transmute(organism = org, n_species = n_species,
                       delta_meanlog = as.numeric(dm[1]), dm_status = dm[2],
                       ratio_sdlog = as.numeric(rs[1]), rs_status = rs[2],
                       model, scenario, median_spp_lost, q25_spp_lost, q75_spp_lost)
  })
}

plot_extinction_vs_lognormal_shape <- function(organisms, output_dir, summary_dir, timestamp,
                                               scenario = "FreqCalibrated",
                                               bird_groups = c("antbirds", "tyrannidae",
                                                               "birds_ranges", "finches")) {
  d <- collect_extinction_shape_data(organisms, output_dir)
  if (nrow(d) == 0) { message("  extinction vs lognormal shape: no organisms with fit status; skipped"); return(invisible(NULL)) }
  skipped <- setdiff(organisms, d$organism)
  if (length(skipped) > 0)
    message("  extinction vs lognormal shape: skipped (old-format gamma report or no extinction status): ",
            paste(skipped, collapse = ", "))
  sc <- scenario
  d <- d |>
    dplyr::filter(scenario == sc) |>
    dplyr::mutate(pct = 100 * median_spp_lost / n_species,
                  lo  = 100 * q25_spp_lost / n_species,
                  hi  = 100 * q75_spp_lost / n_species,
                  model = factor(model, c("Neutral", "Shifted", "Clustered")))
  n_org <- dplyr::n_distinct(d$organism)
  if (n_org < 3) { message("  extinction vs lognormal shape: fewer than 3 organisms; skipped"); return(invisible(NULL)) }

  blue <- "#257de0"; ink <- "#191919"; ink2 <- "#666666"
  fit_levels <- c("Estimated", "Fixed at plant value (fit failed or off)")
  rho_label <- function(z) {
    z <- z[z$fit == "Estimated", ]
    one <- function(w) {
      if (nrow(w) < 3) return(sprintf("n = %d estimated", nrow(w)))
      ct <- suppressWarnings(stats::cor.test(w$x, w$pct, method = "spearman"))
      sprintf("%.2f (p = %.2g, n = %d)", ct$estimate, ct$p.value, nrow(w))
    }
    nb <- z[!z$organism %in% bird_groups, ]
    paste0("Spearman rho = ", one(z), "; without birds ", one(nb))
  }
  panel <- function(xvar, svar, xlab, ref, xscale) {
    dd <- d; dd$x <- dd[[xvar]]
    dd$fit <- factor(ifelse(dd[[svar]] == "active", fit_levels[1], fit_levels[2]), fit_levels)
    rho <- dd |> dplyr::group_by(model) |> dplyr::group_modify(~ tibble::tibble(lab = rho_label(.x)))
    ggplot(dd, aes(x, pct)) +
      geom_vline(xintercept = ref, colour = "#c8c8c8", linewidth = 0.4, linetype = "22") +
      geom_linerange(aes(ymin = lo, ymax = hi), colour = blue, alpha = 0.45, linewidth = 0.6) +
      geom_point(aes(shape = fit), colour = blue, fill = blue, size = 2.4, stroke = 0.9) +
      ggrepel::geom_text_repel(data = function(z) z[z$fit == fit_levels[1], ], aes(label = organism),
                               size = 2.3, colour = ink2, segment.colour = "#bdbdbd", segment.size = 0.25,
                               max.overlaps = 30, min.segment.length = 0.1, seed = 1) +
      geom_text(data = rho, aes(label = lab), x = -Inf, y = Inf, hjust = -0.03, vjust = 1.4,
                size = 2.7, colour = ink, inherit.aes = FALSE) +
      facet_wrap(~model, ncol = 1) + xscale +
      scale_shape_manual(values = c(21, 1), name = NULL, drop = FALSE) +
      labs(x = xlab, y = "% of simulated species extinct (median, IQR)") +
      theme_minimal(base_size = 10) +
      theme(panel.grid.minor = element_blank(),
            panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
            strip.text = element_text(face = "bold", hjust = 0, colour = ink),
            axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink),
            legend.position = "top")
  }
  p <- panel("delta_meanlog", "dm_status", "delta_meanlog (animal - plant log-normal meanlog; pseudo-log axis)", 0,
             scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 0.25),
                                breaks = c(-4, -1.5, -0.5, 0, 0.5, 1, 2, 4, 8))) |
       panel("ratio_sdlog", "rs_status", "ratio_sdlog (animal / plant log-normal sdlog)", 1,
             scale_x_continuous())
  p <- p + patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(
      title = sprintf("Extinction vs. shift in range-size distribution, %d organisms (%s deforestation scenario)",
                      n_org, scenario),
      caption = paste0("Dashed lines: no difference from plants. Hollow points (unlabelled on the right): value fixed at the plant ",
                       "default, not estimated; excluded from rho.\nBars: interquartile range across replicate deforestation runs. ",
                       "% = species lost / simulated species (rows of neutral_species_extinction_status.csv)."),
      theme = theme(plot.title = element_text(size = 11, face = "bold", colour = ink),
                    plot.caption = element_text(size = 7.5, colour = ink2, hjust = 0),
                    legend.position = "top"))
  stem <- file.path(summary_dir, paste0("extinction_vs_lognormal_shape_", timestamp))
  ggsave(paste0(stem, ".pdf"), p, width = 12, height = 11, bg = "white")
  ggsave(paste0(stem, ".png"), p, width = 12, height = 11, dpi = 200, bg = "white")
  utils::write.csv(dplyr::select(d, -dplyr::any_of("fit")), paste0(stem, "_data.csv"), row.names = FALSE)
  message("  Wrote: extinction_vs_lognormal_shape_", timestamp, ".pdf/.png/_data.csv")
  invisible(d)
}
