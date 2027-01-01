# Publication Figure 3: extinction and IUCN
#   fig_iucn_rings()   IUCN composition as concentric rings, one per category,
#                      each split by organism (panel c of the figure)
#   fig_iucn_stack()   earlier panel c, no longer used in the figure:
#                      IUCN composition (100% stacked, Figure 2 organisms, mean
#                      species per simulation across the spatial models, headline
#                      scenario only) with ribbons into a second column that
#                      expands VU, EN, CR and Extinct, and a third column that
#                      splits each of those by organism

AMANI_IUCN_EXT_COL <- "#4A0A02"

# Ratio-based Hymenoptera for the Figure 3 panels (apply_hymenoptera_ratios()):
# adds "Other Hymenoptera" with the Other_hymenoptera dataset's extinction and
# IUCN results scaled to its ratio-based richness. Applied once; a pub that already
# has it is returned unchanged.
.with_hym_ratios <- function(pub, value_col = "gamma_lower",
                             hymenoptera_ratios = PUB_SETTINGS$hymenoptera_ratios) {
  if (is.null(hymenoptera_ratios) || isTRUE(pub$hymenoptera_from_ratios)) return(pub)
  apply_hymenoptera_ratios(pub, hymenoptera_ratios, value_col)
}

# Organisms for every Figure 3 panel: the Figure 2 set (fig_gamma_treemap();
# Lepidoptera as moths + butterflies, ants and bees as their own datasets).
# In ratio mode this includes "Other Hymenoptera" (Other_hymenoptera results
# scaled, see .with_hym_ratios()) and not the umbrella dataset, so nothing is
# double counted. Without ratios the umbrella Hymenoptera dataset is added
# instead; ants and bees are nested in it, so pooled IUCN totals count their
# species twice.
fig3_organisms <- function(pub, value_col = "gamma_lower",
                           hymenoptera_ratios = PUB_SETTINGS$hymenoptera_ratios) {
  pub <- .with_hym_ratios(pub, value_col, hymenoptera_ratios)
  orgs <- gamma_treemap_organisms(pub, value_col = value_col)$organism
  if (isTRUE(pub$hymenoptera_from_ratios)) return(orgs)
  union(orgs, intersect("Hymenoptera", pub$summary$organism))
}

# Mean species count per IUCN category for the Figure 2 organisms: each
# organism's counts for `scenario` (default the headline scenario,
# PUB_SETTINGS$headline) are summed over the spatial models and divided by the
# number of models, then (if `by` is NULL) summed over organisms. CR/EX
# is split into critically endangered (CR) and completely lost (Ext, 100%
# range loss). Ext is the modelled species loss (pub$extinction$median_spp_lost)
# for the same organism x model x scenario; CR = CR/EX - Ext.
# The simulated pools are sized to the best estimate (gamma_best), so counts are
# rescaled to sum to `value_col` (default the minimum predicted richness, as in
# Figure 2) for each organism. Organisms' own percentages don't change.
.iucn_pooled_counts <- function(pub, value_col = "gamma_lower", by = NULL,
                                scenario = PUB_SETTINGS$headline$scenario) {
  pub <- .with_hym_ratios(pub, value_col)
  pub$iucn <- pub$iucn[pub$iucn$scenario %in% scenario, ]
  orgs <- fig3_organisms(pub, value_col)
  no_iucn <- setdiff(orgs, pub$iucn$organism)
  # Warn once per figure (fig_iucn_stack() calls this with by = NULL first)
  if (length(no_iucn) > 0 && is.null(by))
    warning("No IUCN classification data (missing ",
            "*iucn_threat_classification_data.rds) for: ",
            paste(no_iucn, collapse = ", "),
            ". These organisms are absent from the IUCN panel.", call. = FALSE)
  key <- c("organism", "model", "scenario")

  per_org <- pub$iucn |>
    dplyr::filter(organism %in% orgs) |>
    dplyr::left_join(
      dplyr::select(pub$extinction, dplyr::all_of(key), ext = median_spp_lost),
      by = key) |>
    dplyr::mutate(
      ext = dplyr::if_else(iucn_category == "CR/EX",
                           pmin(dplyr::coalesce(ext, 0), count), 0),
      cr  = dplyr::if_else(iucn_category == "CR/EX", count - ext, 0)) |>
    dplyr::mutate(
      .by = dplyr::all_of(key),
      to_gamma = pub$summary[[value_col]][match(organism, pub$summary$organism)] /
        sum(count),
      dplyr::across(c(count, ext, cr), \(x) x * to_gamma)) |>
    dplyr::summarise(.by = organism,
                     n_sims = dplyr::n_distinct(model, scenario),
                     NT = sum(count[iucn_category == "NT/LC"]) / n_sims,
                     VU = sum(count[iucn_category == "VU"]) / n_sims,
                     EN = sum(count[iucn_category == "EN"]) / n_sims,
                     CR = sum(cr) / n_sims, Ext = sum(ext) / n_sims) |>
    dplyr::select(-n_sims)

  if (is.null(by)) dplyr::summarise(per_org, dplyr::across(-organism, sum)) else per_org
}

# Smooth S-shaped ribbon between two vertical segments
.ribbon_poly <- function(x0, x1, l_lo, l_hi, r_lo, r_hi, id, n = 40) {
  t <- seq(0, 1, length.out = n)
  s <- t^2 * (3 - 2 * t)
  data.frame(x = c(x0 + (x1 - x0) * t, rev(x0 + (x1 - x0) * t)),
             y = c(l_lo + (r_lo - l_lo) * s, rev(l_hi + (r_hi - l_hi) * s)),
             id = id)
}

.fmt_n <- function(n) ifelse(n > 0 & n < 1, "<1", scales::comma(round(n)))
.fmt_pct <- function(x) ifelse(x < 0.01, scales::percent(x, 0.1), scales::percent(x, 1))

# Push label positions apart (bottom to top, then back down from `top`) so
# neighbours are at least `gap` apart
.spread_y <- function(y, gap, top = Inf, bottom = -Inf) {
  o <- order(y); ys <- pmax(y[o], bottom)
  for (i in seq_along(ys)[-1]) ys[i] <- max(ys[i], ys[i - 1] + gap)
  for (i in rev(seq_along(ys)[-length(ys)])) ys[i] <- min(ys[i], ys[i + 1] - gap)
  if (length(ys) && ys[length(ys)] > top) ys <- ys - (ys[length(ys)] - top)
  y[o] <- ys
  y
}

# Layout of stacked organism segments between lo and hi (top = first organism)
.org_seg <- function(d, lo, hi) {
  d <- d[order(d$organism), ]
  d$share <- d$n / sum(d$n)
  d$ymax <- hi - (cumsum(d$share) - d$share) * (hi - lo)
  d$ymin <- hi - cumsum(d$share) * (hi - lo)
  d
}

# Layout: all-species stack in the centre; VU and EN fan out to the left and
# CR and Extinct to the right (each side rescaled), and every expanded bar is
# split by organism on the outer side. A reference bar (organisms in all
# species) at the far right gives the baseline for over/under-representation.
# width_mm: final figure width, used to size text relative to bar height
# (text below min_text_pt moves outside the bar on a leader line).
fig_iucn_stack <- function(pub, value_col = "gamma_lower", gap = 0.04,
                           width_mm = PUB_SETTINGS$fig_width_double,
                           min_text_pt = 5, max_text_pt = 7) {
  pub <- .with_hym_ratios(pub, value_col)
  # --- Geometry (x units) --------------------------------------------------------
  wo <- 1.6                         # organism bar width
  xlo <- 5.2                        # left organism bars: left edge
  xle <- xlo + wo + 1.8; we <- 0.5  # left expanded bars (VU, EN)
  xc  <- xle + we + 1.8; wc <- 1.3  # centre bar
  xre <- xc + wc + 1.8              # right expanded bars (CR, Ext)
  xro <- xre + we + 1.8             # right organism bars: left edge
  xf  <- xro + wo + 4.1             # reference bar
  x_max <- xf + wo + 5.2
  x_min <- 0.2
  k <- 6                            # one y unit = k x units (coord_fixed)
  mm_x <- width_mm * 0.72 / (x_max - x_min)
  mm_y <- k * mm_x
  max_sz <- max_text_pt / ggplot2::.pt
  min_sz <- min_text_pt / ggplot2::.pt

  # --- Centre column -------------------------------------------------------------
  cnt <- unlist(.iucn_pooled_counts(pub, value_col))
  p <- cnt / sum(cnt)
  cats <- c("NT", "VU", "EN", "CR", "Ext")
  cat_lab <- c(NT = "NT/LC", VU = "VU", EN = "EN", CR = "CR", Ext = "Extinct")
  fills <- c(NT = AMANI_IUCN_COLS[["NT/LC"]], VU = AMANI_IUCN_COLS[["VU"]],
             EN = AMANI_IUCN_COLS[["EN"]], CR = AMANI_IUCN_COLS[["CR/EX"]],
             Ext = AMANI_IUCN_EXT_COL)

  centre <- data.frame(cat = cats, share = p[cats], n = cnt[cats])
  centre$ymin <- cumsum(c(0, head(centre$share, -1)))
  centre$ymax <- cumsum(centre$share)
  centre$fill <- fills[centre$cat]

  # Expanded bars: each side rescaled to fill 0-1 (bottom to top as listed)
  expand_side <- function(side_cats, x) {
    rs <- p[side_cats] / sum(p[side_cats])
    h <- rs * (1 - gap * (length(side_cats) - 1))
    ymax <- cumsum(h + gap) - gap
    data.frame(cat = side_cats, ymin = ymax - h, ymax = ymax, share = p[side_cats],
               n = cnt[side_cats], x = x, fill = fills[side_cats],
               side = if (x < xc) "L" else "R")
  }
  expanded <- rbind(expand_side(c("VU", "EN"), xle), expand_side(c("CR", "Ext"), xre))

  # --- Organism bars ---------------------------------------------------------------
  by_org <- .iucn_pooled_counts(pub, value_col, by = "organism")
  lv <- organism_levels(pub)
  lv <- lv[lv %in% by_org$organism]
  org_long <- by_org |>
    tidyr::pivot_longer(-organism, names_to = "cat", values_to = "n") |>
    dplyr::mutate(organism = factor(organism, levels = lv))
  tax <- pub$organisms |>
    dplyr::distinct(organism, taxon_group) |>
    dplyr::filter(organism %in% lv)
  tax_col <- setNames(AMANI_TAXON_COLS[tax$taxon_group[match(lv, tax$organism)]], lv)

  org_bars <- do.call(rbind, lapply(seq_len(nrow(expanded)), \(i) {
    e <- expanded[i, ]
    d <- .org_seg(org_long[org_long$cat == e$cat, ], e$ymin, e$ymax)
    d$side <- e$side
    d$x <- if (e$side == "L") xlo else xro
    d
  }))
  ref <- org_long |>
    dplyr::summarise(n = sum(n), .by = organism) |>
    .org_seg(0, 1)
  ref$cat <- "All"; ref$side <- "R"; ref$x <- xf

  segs <- rbind(org_bars, ref) |>
    dplyr::mutate(
      fill = tax_col[as.character(organism)],
      mid_y = (ymin + ymax) / 2,
      h_mm = (ymax - ymin) * mm_y,
      lab_in = paste0(.fmt_n(n), "\n(", .fmt_pct(share), ")"),
      # text sized to the segment height (two lines) and bar width
      sz = pmin(0.85 * h_mm / 2.4,
                0.95 * wo * mm_x / (0.6 * pmax(nchar(.fmt_n(n)), nchar(.fmt_pct(share)) + 2)),
                max_sz),
      inside = sz >= min_sz,
      uuid = unname(PHYLOPIC_UUIDS[ORGANISM_PHYLOPIC[as.character(organism)]]),
      aspect = .phylopic_aspect(uuid),
      sil_h = pmin(0.85 * (ymax - ymin), 0.85 * wo / (k * aspect)),
      lab_out = ifelse(side == "L",
                       paste0(organism, "  ", .fmt_n(n), " (", .fmt_pct(share), ")"),
                       paste0(organism, "  ", .fmt_n(n), " (", .fmt_pct(share), ")")))
  inside <- dplyr::filter(segs, inside)
  # Silhouette for every segment above 5% of its column, sized to fit
  sil <- dplyr::filter(segs, !is.na(uuid), share > 0.05, sil_h * mm_y >= 1)

  # Segments too short for text: name + count on a leader line to the outer
  # side. Segments averaging under 0.5 species are left unlabelled.
  outside <- segs |>
    dplyr::filter(!inside, n >= 0.5) |>
    dplyr::mutate(edge = ifelse(side == "L", x, x + wo),
                  lab_x = ifelse(side == "L", edge - 0.9, edge + 0.9)) |>
    dplyr::group_by(cat) |>
    dplyr::mutate(lab_y = .spread_y(mid_y, 1.3 * min_sz / mm_y, top = 0.99, bottom = 0.01)) |>
    dplyr::ungroup()

  # --- Ribbons -------------------------------------------------------------------
  ribbon_set <- \(rows) do.call(rbind, lapply(rows, \(r) {
    e <- expanded[expanded$cat == r$cat, ]; ce <- centre[centre$cat == r$cat, ]
    if (r$kind == "S") {
      if (e$side == "L") .ribbon_poly(xle + we, xc, e$ymin, e$ymax, ce$ymin, ce$ymax, r$cat)
      else .ribbon_poly(xc + wc, xre, ce$ymin, ce$ymax, e$ymin, e$ymax, r$cat)
    } else {
      if (e$side == "L") .ribbon_poly(xlo + wo, xle, e$ymin, e$ymax, e$ymin, e$ymax, r$cat)
      else .ribbon_poly(xre + we, xro, e$ymin, e$ymax, e$ymin, e$ymax, r$cat)
    }
  }))
  rib_s <- ribbon_set(lapply(expanded$cat, \(ct) list(cat = ct, kind = "S")))
  rib_f <- ribbon_set(lapply(expanded$cat, \(ct) list(cat = ct, kind = "F")))
  rib_s$fill <- fills[rib_s$id]; rib_f$fill <- fills[rib_f$id]

  # --- Labels: count, with % of all species below ----------------------------------
  lab_cat <- expanded |>
    dplyr::mutate(label = paste0(cat_lab[cat], "\n", .fmt_n(n), "\n(",
                                 scales::percent(share, 0.1), ")"),
                  lx = ifelse(side == "L", xlo + wo + 0.15, xre + we + 0.15)) |>
    dplyr::group_by(side) |>
    dplyr::mutate(ly = .spread_y((ymin + ymax) / 2, 3.4 * min_sz / mm_y, top = 1, bottom = 0.1)) |>
    dplyr::ungroup()
  lab_nt <- centre[centre$cat == "NT", ] |>
    dplyr::mutate(label = paste0("NT/LC\n", .fmt_n(n), "\n(", .fmt_pct(share), ")"),
                  y = (ymin + ymax) / 2)

  # --- Plot ------------------------------------------------------------------------
  # Fills are literal colours (IUCN and taxon colours share one scale); the
  # legend lists taxon groups only.
  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = rib_s, ggplot2::aes(x, y, group = id, fill = fill),
                          alpha = 0.45) +
    ggplot2::geom_polygon(data = rib_f, ggplot2::aes(x, y, group = id, fill = fill),
                          alpha = 0.25) +
    ggplot2::geom_rect(data = centre, ggplot2::aes(xmin = xc, xmax = xc + wc,
                                                   ymin = ymin, ymax = ymax, fill = fill)) +
    ggplot2::geom_rect(data = expanded, ggplot2::aes(xmin = x, xmax = x + we,
                                                     ymin = ymin, ymax = ymax, fill = fill)) +
    ggplot2::geom_rect(data = segs, ggplot2::aes(xmin = x, xmax = x + wo,
                                                 ymin = ymin, ymax = ymax, fill = fill),
                       colour = "white", linewidth = 0.2) +
    purrr::map(seq_len(nrow(sil)), \(i) rphylopic::geom_phylopic(
      data = sil[i, ], ggplot2::aes(x = x + wo / 2, y = mid_y, uuid = uuid),
      height = sil$sil_h[i], fill = "white", alpha = 1, inherit.aes = FALSE)) +
    ggplot2::geom_text(data = inside,
                       ggplot2::aes(x = x + wo / 2, y = mid_y, label = lab_in, size = sz),
                       colour = "black", fontface = "bold", lineheight = 0.85) +
    ggplot2::geom_segment(data = outside,
                          ggplot2::aes(x = edge, xend = ifelse(side == "L", lab_x + 0.1, lab_x - 0.1),
                                       y = mid_y, yend = lab_y),
                          colour = "grey40", linewidth = 0.2) +
    ggplot2::geom_text(data = outside,
                       ggplot2::aes(x = lab_x, y = lab_y, label = lab_out,
                                    hjust = ifelse(side == "L", 1, 0)),
                       size = min_sz, colour = "black") +
    ggplot2::geom_text(data = lab_cat,
                       ggplot2::aes(x = lx, y = ly, label = label),
                       size = min_sz * 1.1, hjust = 0, lineheight = 0.85) +
    ggplot2::geom_text(data = lab_nt,
                       ggplot2::aes(x = xc + wc / 2, y = y, label = label),
                       size = min_sz * 1.1, lineheight = 0.85) +
    ggplot2::scale_size_identity() +
    ggplot2::scale_fill_identity(guide = "legend", name = "Taxon group",
                                 breaks = unname(AMANI_TAXON_COLS),
                                 labels = names(AMANI_TAXON_COLS)) +
    ggplot2::coord_fixed(ratio = k, expand = FALSE, clip = "off") +
    ggplot2::scale_x_continuous(
      limits = c(x_min, x_max),
      breaks = c(xlo + wo / 2, xle + we / 2, xc + wc / 2, xre + we / 2,
                 xro + wo / 2, xf + wo / 2),
      labels = c("Organisms in\ncategory", "VU, EN\n(rescaled)", "All species",
                 "CR, Extinct\n(rescaled)", "Organisms in\ncategory",
                 "Organisms in\nall species")) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(0.01)) +
    ggplot2::labs(x = NULL, y = NULL,
                  caption = paste0(
                    "Counts apply the simulated % in each category to the minimum predicted richness (Fig. 2),\n",
                    "as for the minimum estimate in (a).")) +
    theme_amani_pub() +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                   axis.ticks.y = ggplot2::element_blank(),
                   axis.title.y = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   legend.position = "bottom",
                   plot.caption = ggplot2::element_text(hjust = 0, size = 6))
}


# Annular sector (clockwise from 12 o'clock) as a polygon
.arc_poly <- function(r_in, r_out, a0, a1, id) {
  a <- seq(a0, a1, length.out = max(2, ceiling((a1 - a0) / (pi / 180)) + 1))
  data.frame(x = c(r_out * sin(a), rev(r_in * sin(a))),
             y = c(r_out * cos(a), rev(r_in * cos(a))), id = id)
}

# SUPERSEDED first draft, replaced by fig_iucn_rings() below. Safe to delete
# from here through the closing brace of .fig_iucn_rings_v1().
# First circular alternative to fig_iucn_stack(): one concentric ring per IUCN
# category (inside to outside: Extinct, CR, EN, VU) plus an outer reference
# ring (organisms in all species). Every ring is a 100% composition by
# organism, so rings are compared by angle; NT/LC (the remainder) is reported
# in the centre. A wedge left of 12 o'clock is kept empty for the ring labels
# (category, mean species count, % of all species).
.fig_iucn_rings_v1 <- function(pub, value_col = "gamma_lower", gap_deg = 50,
                           r0 = 1.3, ring_w = 1, ring_gap = 0.12,
                           label_min_share = 0.015,
                           width_mm = PUB_SETTINGS$fig_width_double,
                           text_pt = 6) {
  pub <- .with_hym_ratios(pub, value_col)
  cnt <- unlist(.iucn_pooled_counts(pub, value_col))
  p <- cnt / sum(cnt)
  cat_lab <- c(Ext = "Extinct", CR = "CR", EN = "EN", VU = "VU", All = "All species")
  strip_col <- c(Ext = AMANI_IUCN_EXT_COL, CR = AMANI_IUCN_COLS[["CR/EX"]],
                 EN = AMANI_IUCN_COLS[["EN"]], VU = AMANI_IUCN_COLS[["VU"]],
                 All = "grey60")

  by_org <- .iucn_pooled_counts(pub, value_col, by = "organism")
  lv <- organism_levels(pub)
  lv <- lv[lv %in% by_org$organism]
  tax <- dplyr::distinct(pub$organisms, organism, taxon_group)
  tax_col <- setNames(AMANI_TAXON_COLS[tax$taxon_group[match(lv, tax$organism)]], lv)

  org_long <- tidyr::pivot_longer(by_org, -organism, names_to = "cat", values_to = "n")
  org_long <- dplyr::bind_rows(
    dplyr::filter(org_long, cat != "NT"),
    dplyr::summarise(org_long, n = sum(n), cat = "All", .by = organism))

  # --- Ring geometry ---------------------------------------------------------------
  ring_lv <- names(cat_lab)
  rings <- org_long |>
    dplyr::summarise(n = sum(n), .by = cat) |>
    dplyr::filter(n > 0) |>
    dplyr::mutate(cat = factor(cat, levels = ring_lv)) |>
    dplyr::arrange(cat) |>
    dplyr::mutate(i = dplyr::row_number(),
                  r_in = r0 + (i - 1) * (ring_w + ring_gap),
                  r_out = r_in + ring_w,
                  share = ifelse(cat == "All", NA, n / sum(cnt)),
                  label = ifelse(
                    cat == "All",
                    paste0(cat_lab[as.character(cat)], "\n", .fmt_n(n)),
                    paste0(cat_lab[as.character(cat)], "\n", .fmt_n(n), " (",
                           ifelse(share < 0.001, "<0.1%", scales::percent(share, 0.1)), ")")),
                  fill = strip_col[as.character(cat)])
  r_max <- max(rings$r_out)
  a_span <- 2 * pi - gap_deg * pi / 180

  segs <- org_long |>
    dplyr::filter(n > 0, cat %in% rings$cat) |>
    dplyr::mutate(organism = factor(organism, levels = lv)) |>
    dplyr::arrange(cat, organism) |>
    dplyr::mutate(share = n / sum(n), a1 = cumsum(share) * a_span,
                  a0 = a1 - share * a_span, .by = cat) |>
    dplyr::left_join(dplyr::select(rings, cat, r_in, r_out) |>
                       dplyr::mutate(cat = as.character(cat)), by = "cat") |>
    dplyr::mutate(id = paste(cat, organism), fill = tax_col[as.character(organism)],
                  a_mid = (a0 + a1) / 2, r_mid = (r_in + r_out) / 2,
                  arc = r_mid * (a1 - a0),
                  uuid = unname(PHYLOPIC_UUIDS[ORGANISM_PHYLOPIC[as.character(organism)]]),
                  aspect = .phylopic_aspect(uuid),
                  # upright silhouette must fit both across the ring and along the arc
                  sil_h = 0.75 * pmin(ring_w, arc) / pmax(1, aspect))
  polys <- purrr::pmap_dfr(
    dplyr::select(segs, r_in, r_out, a0, a1, id), .arc_poly) |>
    dplyr::left_join(dplyr::select(segs, id, fill), by = "id")
  strips <- purrr::pmap_dfr(
    dplyr::transmute(rings, r_in, r_out, a0 = -3.5 * pi / 180, a1 = -1 * pi / 180,
                     id = as.character(cat)), .arc_poly) |>
    dplyr::left_join(dplyr::transmute(rings, id = as.character(cat), fill), by = "id")

  lim <- r_max + 4.2
  mm <- width_mm / (2 * lim)
  sz <- text_pt / ggplot2::.pt
  sil <- dplyr::filter(segs, !is.na(uuid), sil_h * mm >= 1.5)
  # Organism names on the outermost ring only (segments above label_min_share)
  outer <- segs |>
    dplyr::filter(r_out == r_max, share >= label_min_share) |>
    dplyr::mutate(label = paste0(organism, "\n", .fmt_n(n), " (", .fmt_pct(share), ")"),
                  lx = (r_max + 0.25) * sin(a_mid), ly = (r_max + 0.25) * cos(a_mid))

  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = polys, ggplot2::aes(x, y, group = id, fill = fill),
                          colour = "white", linewidth = 0.2) +
    ggplot2::geom_polygon(data = strips, ggplot2::aes(x, y, group = id, fill = fill)) +
    purrr::map(seq_len(nrow(sil)), \(i) rphylopic::geom_phylopic(
      data = sil[i, ], ggplot2::aes(x = r_mid * sin(a_mid), y = r_mid * cos(a_mid),
                                    uuid = uuid),
      height = sil$sil_h[i], fill = "white", alpha = 1, inherit.aes = FALSE)) +
    ggplot2::geom_text(data = rings,
                       ggplot2::aes(x = -0.12 - r_out * sin(3.5 * pi / 180),
                                    y = (r_in + r_out) / 2, label = label),
                       hjust = 1, size = sz, lineheight = 0.85) +
    ggplot2::geom_text(data = outer,
                       ggplot2::aes(x = lx, y = ly, label = label,
                                    hjust = ifelse(lx >= 0, 0, 1)),
                       size = sz, lineheight = 0.85) +
    ggplot2::annotate("text", x = 0, y = 0, size = sz, lineheight = 0.85,
                      label = paste0("NT/LC\n", .fmt_n(cnt[["NT"]]), "\n(",
                                     scales::percent(p[["NT"]], 0.1), ")")) +
    ggplot2::scale_fill_identity(guide = "legend", name = "Taxon group",
                                 breaks = unname(AMANI_TAXON_COLS),
                                 labels = names(AMANI_TAXON_COLS)) +
    ggplot2::coord_fixed(xlim = c(-lim, lim), ylim = c(-r_max - 0.8, r_max + 0.8),
                         expand = FALSE, clip = "off") +
    ggplot2::labs(x = NULL, y = NULL) +
    theme_amani_pub() +
    ggplot2::theme(axis.text = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   axis.line = ggplot2::element_blank(),
                   panel.border = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   legend.position = "bottom")
}


# Blend colours `a` towards `b` by `t` (0 = a, 1 = b), vectorised
.mix_col <- function(a, b, t) {
  m <- col2rgb(a) * rep(1 - t, each = 3) + col2rgb(b) * rep(t, each = 3)
  grDevices::rgb(m[1, ], m[2, ], m[3, ], maxColorValue = 255)
}

# DRAFT circular IUCN figure: one concentric ring per IUCN category (inside
# to outside: CR + Extinct, EN, VU, NT/LC). Every ring is a 100% composition
# by organism, so rings are compared by angle. Rings take their IUCN colour;
# organisms are shades of it, invertebrates fading towards white and
# vertebrates (inverted) darkening towards black. A wedge left of 12 o'clock
# is kept empty for the ring labels (category, mean species count, % of all
# species).
fig_iucn_rings <- function(pub, value_col = "gamma_lower", gap_deg = 50,
                           r0 = 1.6, ring_w = 1, ring_gap = 0.12,
                           max_tint = 0.65, max_shade = 0.6,
                           label_min_share = 0.015,
                           width_mm = PUB_SETTINGS$fig_width_double,
                           text_pt = 6) {
  pub <- .with_hym_ratios(pub, value_col)
  cnt <- unlist(.iucn_pooled_counts(pub, value_col))
  cat_lab <- c(CREx = "CR + Extinct", EN = "EN", VU = "VU", NT = "NT/LC")
  ring_col <- c(CREx = AMANI_IUCN_COLS[["CR/EX"]], EN = AMANI_IUCN_COLS[["EN"]],
                VU = AMANI_IUCN_COLS[["VU"]], NT = AMANI_IUCN_COLS[["NT/LC"]])

  by_org <- .iucn_pooled_counts(pub, value_col, by = "organism")
  lv <- organism_levels(pub)
  lv <- lv[lv %in% by_org$organism]
  tax <- dplyr::distinct(pub$organisms, organism, taxon_group)
  # Shade per organism: position within its taxon group sets the blend amount
  is_vert <- setNames(tax$taxon_group[match(lv, tax$organism)] == "Vertebrates", lv)
  blend <- setNames(numeric(length(lv)), lv)
  blend[!is_vert] <- seq(0, max_tint, length.out = sum(!is_vert))
  blend[is_vert] <- seq(0.2, max_shade, length.out = sum(is_vert))

  org_long <- by_org |>
    dplyr::mutate(CREx = CR + Ext) |>
    dplyr::select(-CR, -Ext) |>
    tidyr::pivot_longer(-organism, names_to = "cat", values_to = "n")

  # --- Ring geometry ---------------------------------------------------------------
  rings <- org_long |>
    dplyr::summarise(n = sum(n), .by = cat) |>
    dplyr::filter(n > 0) |>
    dplyr::mutate(cat = factor(cat, levels = names(cat_lab))) |>
    dplyr::arrange(cat) |>
    dplyr::mutate(i = dplyr::row_number(),
                  r_in = r0 + (i - 1) * (ring_w + ring_gap),
                  r_out = r_in + ring_w,
                  share = n / sum(cnt),
                  label = paste0(cat_lab[as.character(cat)], "\n", .fmt_n(n), " (",
                                 ifelse(share < 0.001, "<0.1%",
                                        scales::percent(share, 0.1)), ")"))
  r_max <- max(rings$r_out)
  a_span <- 2 * pi - gap_deg * pi / 180

  segs <- org_long |>
    dplyr::filter(n > 0, cat %in% rings$cat) |>
    dplyr::mutate(organism = factor(organism, levels = lv)) |>
    dplyr::arrange(cat, organism) |>
    dplyr::mutate(share = n / sum(n), a1 = cumsum(share) * a_span,
                  a0 = a1 - share * a_span, .by = cat) |>
    dplyr::left_join(dplyr::select(rings, cat, r_in, r_out) |>
                       dplyr::mutate(cat = as.character(cat)), by = "cat") |>
    dplyr::mutate(id = paste(cat, organism),
                  fill = .mix_col(ring_col[cat],
                                  ifelse(is_vert[as.character(organism)], "black", "white"),
                                  blend[as.character(organism)]),
                  # silhouettes: dark on light segments, white on dark ones
                  sil_col = ifelse(colSums(col2rgb(fill) * c(0.299, 0.587, 0.114)) > 150,
                                   "grey15", "white"),
                  a_mid = (a0 + a1) / 2, r_mid = (r_in + r_out) / 2,
                  arc = r_mid * (a1 - a0),
                  uuid = unname(PHYLOPIC_UUIDS[ORGANISM_PHYLOPIC[as.character(organism)]]),
                  aspect = .phylopic_aspect(uuid),
                  # upright silhouette must fit both across the ring and along the arc
                  sil_h = 0.75 * pmin(ring_w, arc) / pmax(1, aspect))
  polys <- purrr::pmap_dfr(
    dplyr::select(segs, r_in, r_out, a0, a1, id), .arc_poly) |>
    dplyr::left_join(dplyr::select(segs, id, fill), by = "id")

  lim <- r_max + 4.2
  mm <- width_mm / (2 * lim)
  sz <- text_pt / ggplot2::.pt
  sil <- dplyr::filter(segs, !is.na(uuid), sil_h * mm >= 1.5)
  # Organism names on the outermost ring only (segments above label_min_share)
  outer <- segs |>
    dplyr::filter(r_out == r_max, share >= label_min_share) |>
    dplyr::mutate(label = paste0(organism, "\n", .fmt_n(n), " (", .fmt_pct(share), ")"),
                  lx = (r_max + 0.25) * sin(a_mid), ly = (r_max + 0.25) * cos(a_mid))

  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = polys, ggplot2::aes(x, y, group = id, fill = fill),
                          colour = "white", linewidth = 0.2) +
    purrr::map(seq_len(nrow(sil)), \(i) rphylopic::geom_phylopic(
      data = sil[i, ], ggplot2::aes(x = r_mid * sin(a_mid), y = r_mid * cos(a_mid),
                                    uuid = uuid),
      height = sil$sil_h[i], fill = sil$sil_col[i], alpha = 1, inherit.aes = FALSE)) +
    ggplot2::geom_text(data = rings,
                       ggplot2::aes(x = -0.15, y = (r_in + r_out) / 2, label = label),
                       hjust = 1, size = sz, lineheight = 0.85) +
    ggplot2::geom_text(data = outer,
                       ggplot2::aes(x = lx, y = ly, label = label,
                                    hjust = ifelse(lx >= 0, 0, 1)),
                       size = sz, lineheight = 0.85) +
    ggplot2::annotate("text", x = 0, y = 0, size = sz, lineheight = 0.85,
                      label = paste0("All species\n", .fmt_n(sum(cnt)))) +
    ggplot2::scale_fill_identity() +
    ggplot2::coord_fixed(xlim = c(-lim, lim), ylim = c(-r_max - 0.8, r_max + 0.8),
                         expand = FALSE, clip = "off") +
    ggplot2::labs(x = NULL, y = NULL) +
    theme_amani_pub() +
    ggplot2::theme(axis.text = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   axis.line = ggplot2::element_blank(),
                   panel.border = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank())
}


# --- Figure 3a/b: species lost ---------------------------------------------------

# Species lost per organism x model x scenario (Figure 2 organisms) with the
# gamma richness it is expressed against and the taxon group.
#
# The simulations draw from a pool sized to the total-model best estimate
# (`gamma_best` = surrogate + sampling extension), so raw `*_spp_lost` counts
# are only meaningful as a proportion of that pool. The percentage is computed
# against `gamma_best` (`gamma_pool`) and the counts are re-expressed against
# the Figure 2 richness (`value_col`, default "gamma_lower"):
#   count_reported = (count_simulated / gamma_pool) * gamma
# Downstream panels divide the rescaled counts by `gamma`, recovering the
# pool-based percentage.
.extinction_loss_data <- function(pub, value_col = "gamma_lower",
                                  orgs = fig3_organisms(pub, value_col)) {
  pub <- .with_hym_ratios(pub, value_col)
  pub$extinction |>
    dplyr::filter(organism %in% orgs) |>
    dplyr::inner_join(
      dplyr::select(pub$summary, organism,
                    gamma = dplyr::all_of(value_col),
                    gamma_pool = gamma_best),
      by = "organism") |>
    dplyr::mutate(dplyr::across(dplyr::ends_with("_spp_lost"),
                                \(x) x / gamma_pool * gamma)) |>
    dplyr::left_join(dplyr::distinct(pub$organisms, organism, taxon_group),
                     by = "organism") |>
    dplyr::mutate(organism = factor(organism, levels = rev(organism_levels(pub))))
}

# a. Species lost for the headline model x scenario (PUB_SETTINGS$headline):
# median (point), IQR (thick bar) and min-max across replicates (thin line).
# Left: count, with two bars per organism, the pool-based % applied to the
# minimum (`value_col`, Figure 2) and maximum (`upper_col`) richness
# estimates. Right: % of the simulated pool (identical for both estimates).
fig_species_lost <- function(pub, value_col = "gamma_lower",
                             upper_col = "gamma_upper",
                             headline = PUB_SETTINGS$headline) {
  pub <- .with_hym_ratios(pub, value_col)
  orgs <- fig3_organisms(pub, value_col)
  loss <- function(col) {
    .extinction_loss_data(pub, col, orgs) |>
      dplyr::filter(model == headline$model, scenario == headline$scenario)
  }
  d_pct <- loss(value_col)
  d <- dplyr::bind_rows(
    dplyr::mutate(d_pct, richness = "Minimum"),
    dplyr::mutate(loss(upper_col), richness = "Maximum")) |>
    dplyr::mutate(richness = factor(richness, levels = c("Minimum", "Maximum")),
                  # Zero losses cannot sit on a log axis: counts are floored at 1
                  dplyr::across(dplyr::ends_with("_spp_lost"), \(x) pmax(x, 1)))

  panel <- function(d, scale, xlab, log = FALSE, dodge = FALSE) {
    pos <- if (dodge) ggplot2::position_dodge(width = 0.7) else "identity"
    ggplot2::ggplot(d, ggplot2::aes(y = organism, colour = taxon_group,
                                    group = if (dodge) richness else organism)) +
      ggplot2::geom_linerange(ggplot2::aes(xmin = min_spp_lost / scale,
                                           xmax = max_spp_lost / scale),
                              linewidth = 0.3, position = pos) +
      ggplot2::geom_linerange(ggplot2::aes(xmin = q25_spp_lost / scale,
                                           xmax = q75_spp_lost / scale),
                              linewidth = 1.4, position = pos) +
      (if (dodge)
        ggplot2::geom_point(ggplot2::aes(x = median_spp_lost / scale, shape = richness),
                            fill = "white", size = 1.1, stroke = 0.4, position = pos)
       else
        ggplot2::geom_point(ggplot2::aes(x = median_spp_lost / scale),
                            shape = 21, fill = "white", size = 1.1, stroke = 0.4)) +
      scale_color_taxon(name = "Taxon group") +
      (if (log) ggplot2::scale_x_log10(labels = scales::comma)
       else ggplot2::scale_x_continuous(labels = scales::label_percent(scale = 1))) +
      ggplot2::labs(x = xlab, y = NULL) +
      theme_amani_pub()
  }
  a1 <- panel(d, 1, "Count (log scale)", log = TRUE, dodge = TRUE) +
    ggplot2::scale_shape_manual(values = c(Minimum = 21, Maximum = 24),
                                name = "Richness estimate")
  a2 <- panel(d_pct, d_pct$gamma / 100, "% of simulated species pool") +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                   axis.ticks.y = ggplot2::element_blank()) +
    ggplot2::guides(colour = "none")
  patchwork::wrap_plots(a1, a2, guides = "collect") &
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical")
}

# b. Sensitivity: % of gamma richness lost for every spatial model x
# frequency scenario (colour = model, shape = scenario).
fig_extinction_sensitivity <- function(pub, value_col = "gamma_lower",
                                       sensitivity = PUB_SETTINGS$sensitivity,
                                       y_labels = TRUE) {
  pub <- .with_hym_ratios(pub, value_col)
  d <- .extinction_loss_data(pub, value_col) |>
    dplyr::filter(model %in% sensitivity$models,
                  scenario %in% sensitivity$scenarios) |>
    dplyr::mutate(pct_lost = 100 * median_spp_lost / gamma,
                  model = factor(model, levels = sensitivity$models),
                  scenario = factor(scenario, levels = sensitivity$scenarios))

  ggplot2::ggplot(d, ggplot2::aes(x = pct_lost, y = organism,
                                  colour = model, shape = scenario)) +
    ggplot2::geom_point(size = 1.4, alpha = 0.85,
                        position = ggplot2::position_dodge(width = 0.5)) +
    ggplot2::scale_x_continuous(labels = scales::label_percent(scale = 1)) +
    ggplot2::scale_colour_viridis_d(option = PUB_SETTINGS$bright_palette,
                                    end = 0.8, name = "Spatial model") +
    ggplot2::scale_shape_manual(values = c(16, 17, 15, 18), name = "Scenario") +
    ggplot2::labs(x = "Species lost (% of simulated pool, median)", y = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1, order = 1),
                    shape = ggplot2::guide_legend(nrow = 2, order = 2)) +
    theme_amani_pub() +
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical",
                   legend.box.just = "left", legend.margin = ggplot2::margin(0, 0, 0, 0),
                   legend.spacing.y = grid::unit(0, "mm")) +
    (if (y_labels) NULL else
      ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                     axis.ticks.y = ggplot2::element_blank()))
}

# Figure 3 composite: a (species lost) | b (sensitivity) over c (IUCN rings)
fig_extinction <- function(pub, value_col = "gamma_lower") {
  pub <- .with_hym_ratios(pub, value_col)
  # Panel a is two plots. They go into the layout separately, not wrapped as one
  # unit, so that their rows line up with panel b, which has no organism names.
  a <- fig_species_lost(pub, value_col)
  legends <- ggplot2::theme(
    legend.position = "bottom", legend.box = "vertical", legend.box.just = "left",
    legend.margin = ggplot2::margin(0, 0, 0, 0), legend.spacing.y = grid::unit(0.5, "mm"))
  # Fewer axis labels: the panels are narrow and neighbouring labels would touch
  # and the part labels need room above the first row
  room <- function(left = 1, right = 1)
    ggplot2::theme(plot.margin = ggplot2::margin(3.5, right, 1, left, "mm"))
  a1 <- a[[1]] + legends + ggplot2::labs(tag = "a") + theme_pub_tag() + room(right = 3) +
    ggplot2::scale_x_log10(breaks = 10^(0:4), labels = c("1", "10", "100", "1,000", "10,000"))
  a2 <- a[[2]] + ggplot2::labs(x = "% of simulated pool") + room() +
    ggplot2::scale_x_continuous(breaks = 0:10,
                                labels = scales::label_percent(scale = 1, accuracy = 1))
  b <- fig_extinction_sensitivity(pub, value_col, y_labels = FALSE) + legends +
    ggplot2::labs(tag = "b") + theme_pub_tag() + room(left = 3)
  c <- tag_panel(fig_iucn_rings(pub, value_col), "c")
  top <- patchwork::wrap_plots(a1, a2, b, nrow = 1, widths = c(1, 0.8, 2))
  patchwork::wrap_plots(top, c, ncol = 1, heights = c(1, 1.45))
}
