# utils/pub_3_fig_sampling.R — Publication figures, step 3: Figure 1
# (sampling and filtering)
#
# Uses the collectors in utils/pub_1_collect.R and the style in
# utils/pub_2_style.R. The violin figures need rphylopic (and the system
# library librsvg2-dev for its rsvg dependency); the 3D map needs rayshader,
# terra, png and rgl.
#
#   Retained-cell maps
#     fig_retained_cells()           cells coloured by organisms retaining them
#     fig_retained_cells_combined()  + plant completeness x richness as alpha,
#                                    numbered sites outlined with a shadow
#     fig_retained_cells_3d()        rayshader version of the combined map
#     label_retained_cells()         number the top sites on a map + key beside it
#     RETAINED_CELL_SITES            hand-curated site names per grid cell
#   Retention violins (PhyloPic silhouettes)
#     fig_sampling_retention()       % and number of records/cells/species kept
#     fig_cell_distributions()       per-cell completeness/richness before vs after
#   Composite
#     fig_sampling_composite()       Figure 1: both violins over both labelled maps

# =============================================================================
# Retained-cell maps
# =============================================================================

fig_retained_cells <- function(retained,
                               raw_completeness = collect_plant_completeness_raw()) {
  retention_freq <- retained_cell_stats(retained, raw_completeness)
  ctx <- .map_context(retention_freq)

  # Cells and country boundaries go on top of the land fill
  ggplot(retention_freq) +
    .basemap_fill(ctx) +
    .basemap_lines(ctx) +
    geom_sf(aes(fill = n_retained), color = AMANI_MAP_STYLE$cell_outline_col,
            linewidth = AMANI_MAP_STYLE$cell_outline_lwd) +
    # begin = 0.3: the palette's low end is near-white and would read as
    # empty on a map of few, scattered cells
    scale_fill_richness(name = "Organisms\nretaining cell",
                        begin = AMANI_MAP_STYLE$richness_begin,
                        breaks = scales::breaks_pretty()) +
    .coord_map(ctx) +
    labs(title = "Retained cells across organisms",
         subtitle = paste0("Grid cells retained after filtering; n = ",
                           n_distinct(retained$organism), " organisms, ",
                           nrow(retention_freq), " cells")) +
    theme_amani_map()
}

# Combined per-cell map: fill colour = number of organisms retaining the
# cell, fill transparency = RAW plant completeness x richness (floor 20%,
# log10 scale since the product spans orders of magnitude). The cells that
# label_retained_cells() numbers get a thicker outline in the same colour as
# their fill: both take them from select_label_cells(), so the outlined and the
# numbered cells are the same as long as `n_next` is the same.
# (Raw, not the values stored in the cell-filter reports: those are computed
# from the filled plant data and completeness is 1 in every cell — see the
# note in 02_animalAnalysis.R.)
fig_retained_cells_combined <- function(retained,
                                        raw_completeness = collect_plant_completeness_raw(),
                                        n_next = 8) {
  cell_stats <- retained_cell_stats(retained, raw_completeness)
  ctx <- .map_context(cell_stats)

  # Drop shadow for the highlighted cells: the same polygons nudged slightly
  # down-right (a fraction of one cell) and filled with translucent grey.
  hi_cells <- filter(cell_stats,
                     grid_id %in% select_label_cells(cell_stats, n_next)$grid_id)
  cell_bbox <- st_bbox(cell_stats[1, ])
  shadow <- hi_cells
  # sf's affine translation drops the CRS, so re-attach it
  st_geometry(shadow) <- st_set_crs(
    st_geometry(shadow) +
      c(AMANI_MAP_STYLE$shadow_shift * (cell_bbox[["xmax"]] - cell_bbox[["xmin"]]),
        -AMANI_MAP_STYLE$shadow_shift * (cell_bbox[["ymax"]] - cell_bbox[["ymin"]])),
    st_crs(hi_cells))

  ggplot() +
    .basemap_fill(ctx) +
    .basemap_lines(ctx) +
    geom_sf(data = cell_stats,
            aes(fill = n_retained, alpha = plant_complete_richness),
            colour = NA) +
    scale_fill_richness(name = "Organisms\nretaining cell",
                        begin = AMANI_MAP_STYLE$richness_begin,
                        breaks = scales::breaks_pretty()) +
    scale_alpha(name = "Plant\ncompleteness x richness",
                range = c(AMANI_MAP_STYLE$alpha_floor, 1), trans = "log10") +
    geom_sf(data = shadow, fill = AMANI_MAP_STYLE$shadow_fill,
            alpha = AMANI_MAP_STYLE$shadow_alpha, colour = NA) +
    geom_sf(data = hi_cells,
            aes(colour = n_retained), fill = NA,
            linewidth = AMANI_MAP_STYLE$pct_outline_lwd) +
    scale_color_richness(begin = AMANI_MAP_STYLE$richness_begin,
                         guide = "none") +
    .coord_map(ctx) +
    labs(title = "Retained cells across organisms",
         subtitle = paste0("Colour = organisms retaining cell; transparency = plant ",
                           "completeness x richness (log10, floor 20%); n = ",
                           n_distinct(retained$organism), " organisms, ",
                           nrow(cell_stats), " cells\n",
                           "Outlined = top cell of each country and next ", n_next,
                           " overall, by plant completeness x richness x organisms ",
                           "retaining cell")) +
    theme_amani_map()
}

# 3D version of the combined map (rayshader): column height = number of
# organisms retaining the cell, fill colour = RAW plant completeness x richness
# (log10). Heights are rasterised from the cell polygons (px_per_cell pixels per
# cell) and the flat colour map is draped over them as a texture. With
# file = NULL the interactive rgl window is left open (close with
# rgl::close3d()); with a path, a PNG snapshot (plus a separate _legend.png)
# is written and the window closed.
# Uses terra::/rayshader:: prefixes: attaching terra masks tidyr::extract.
fig_retained_cells_3d <- function(retained,
                                  raw_completeness = collect_plant_completeness_raw(),
                                  file = NULL,
                                  px_per_cell = 6,
                                  height_per_organism = 7,  # in pixels
                                  phi = 40, theta = -20, zoom = 0.6,
                                  windowsize = c(1500, 850),
                                  labels = FALSE,       # numbered site labels
                                  n_next = 8,
                                  label_top = 6,        # NULL: label every selected cell
                                  # The top cell of every country is always labelled
                                  label_ranks = NULL,   # extra ranks to always include
                                  # Cells sharing one label, by grid_id (ranks shift
                                  # whenever the retained-cell set changes, so groups
                                  # are keyed on cells, not ranks). Members that are
                                  # not among the selected cells are ignored; their
                                  # current ranks are listed before the name.
                                  label_groups = list(
                                    "Yasuni National Park" = c(17793, 17617, 17442, 17792),
                                    "Rio Urubu State Forest + BDFFP" = c(16292, 16290)),
                                  label_names = TRUE,  # TRUE: "rank. name" instead of rank only
                                  label_text = TRUE,   # FALSE: leader lines only, for text added
                                                       # later at the returned positions
                                  label_size = 2,
                                  label_lift = 4,      # label height above column, in organisms
                                  # labels this close (matrix px) to an earlier one stack;
                                  # wider in x because the text runs to the right
                                  label_near = c(x = 200, y = 60),
                                  # these countries' label text runs to the left of its
                                  # line; the two sides are stacked separately
                                  label_left = c("Guyana", "Suriname"),
                                  label_step = 9) {    # extra lift per stacked label, in organisms
  cell_stats <- retained_cell_stats(retained, raw_completeness)
  ctx <- .map_context(cell_stats)
  bbox <- ctx$bbox

  cell_bbox <- st_bbox(cell_stats[1, ])
  n_x <- round((bbox[["xmax"]] - bbox[["xmin"]]) / (cell_bbox[["xmax"]] - cell_bbox[["xmin"]]))
  n_y <- round((bbox[["ymax"]] - bbox[["ymin"]]) / (cell_bbox[["ymax"]] - cell_bbox[["ymin"]]))

  # Height matrix: organisms retaining each cell, 0 elsewhere
  template <- terra::rast(
    terra::ext(bbox[["xmin"]], bbox[["xmax"]], bbox[["ymin"]], bbox[["ymax"]]),
    ncols = n_x * px_per_cell, nrows = n_y * px_per_cell,
    crs = st_crs(cell_stats)$wkt)
  height_mat <- terra::rasterize(terra::vect(cell_stats), template,
                                 field = "n_retained", background = 0) |>
    rayshader::raster_to_matrix(verbose = FALSE)

  # Colour texture on exactly the same extent / pixel grid; border lines go
  # over the cells here
  texture_gg <- ggplot() +
    .basemap_fill(ctx) +
    geom_sf(data = cell_stats, aes(fill = plant_complete_richness), colour = NA) +
    .basemap_lines(ctx) +
    scale_fill_richness(begin = AMANI_MAP_STYLE$richness_begin, trans = "log10") +
    .coord_map(ctx, expand = FALSE) +
    theme_void() +
    theme(legend.position = "none")
  texture_file <- tempfile(fileext = ".png")
  on.exit(unlink(texture_file), add = TRUE)
  # rayshader matrices are transposed (rows = x), so width = nrow()
  ggsave(texture_file, texture_gg, width = nrow(height_mat) / 100,
         height = ncol(height_mat) / 100, dpi = 100, bg = "white")

  rayshader::plot_3d(png::readPNG(texture_file), height_mat,
                     zscale = 1 / height_per_organism,
                     solid = FALSE, shadow = FALSE, background = "white",
                     windowsize = windowsize, zoom = zoom, phi = phi, theta = theta)
  rayshader::render_camera(phi = phi, theta = theta, zoom = zoom)

  if (labels) {
    # Ranked by plant completeness x richness alone, unlike the 2D map, which
    # also multiplies by organisms retaining the cell: the same site can have a
    # different number in each map
    lab <- .label_table(cell_stats, n_next, rank_by = "plant_complete_richness")
    # Keep the highest-ranked cells overall, every country's top cell (these
    # can rank far lower), any extra ranks and all members of label_groups
    keep <- if (!is.null(label_top)) lab$rank <= label_top else rep(TRUE, nrow(lab))
    keep <- keep | lab$country_top | lab$rank %in% label_ranks |
      lab$grid_id %in% unlist(label_groups)
    lab <- lab[keep, , drop = FALSE]

    # Map coordinates -> matrix indices (rows = x west to east, cols = y north to south)
    lab$mx <- (lab$X - bbox[["xmin"]]) / (bbox[["xmax"]] - bbox[["xmin"]]) * nrow(height_mat)
    lab$my <- (bbox[["ymax"]] - lab$Y) / (bbox[["ymax"]] - bbox[["ymin"]]) * ncol(height_mat)
    lab$mx <- pmin(pmax(round(lab$mx), 1), nrow(height_mat))
    lab$my <- pmin(pmax(round(lab$my), 1), ncol(height_mat))
    lab$h <- height_mat[cbind(lab$mx, lab$my)]

    # One label per entity: a single cell, or a group of cells sharing a name
    lab$ent <- as.character(lab$rank)
    lab$grp_name <- NA_character_
    for (g in names(label_groups)) {
      in_g <- lab$grid_id %in% label_groups[[g]]
      lab$ent[in_g] <- g
      lab$grp_name[in_g] <- g
    }
    ents <- lab |>
      dplyr::group_by(ent) |>
      dplyr::summarise(ax = round(mean(mx)), ay = round(mean(my)), h = max(h),
                       rank_min = min(rank),
                       left = all(country %in% label_left),
                       ranks = paste(sort(rank), collapse = ", "),
                       name = dplyr::first(dplyr::coalesce(grp_name,
                                                           gsub("\n", " ", label))),
                       .groups = "drop") |>
      dplyr::arrange(rank_min) |>
      dplyr::mutate(text = dplyr::case_when(
        !label_names ~ ranks,
        ent %in% names(label_groups) ~ paste0(ranks, ". ", name),
        TRUE ~ name))

    # Stack labels vertically when they sit close to an earlier (higher-ranked) one
    near <- vapply(seq_len(nrow(ents)), function(i) {
      prev <- which(ents$left == ents$left[i])
      prev <- prev[prev < i]
      sum(abs(ents$ax[prev] - ents$ax[i]) < label_near[["x"]] &
            abs(ents$ay[prev] - ents$ay[i]) < label_near[["y"]])
    }, numeric(1))
    ents$z <- ents$h + label_lift + label_step * near

    zs <- 1 / height_per_organism
    # Top of each leader line as a fraction of the image (x from the left, y
    # from the bottom)
    top <- rgl::rgl.user2window(ents$ax - nrow(height_mat) / 2, (ents$z + 3) / zs,
                                ents$ay - ncol(height_mat) / 2)
    ents$img_x <- top[, 1]; ents$img_y <- top[, 2]
    for (i in seq_len(nrow(ents))) {
      # Text only (alpha = 0 hides rayshader's line, which depth-tests away
      # behind neighbouring columns); leader lines are drawn below instead
      if (label_text) rayshader::render_label(height_mat,
                              text = if (ents$left[i]) paste0(ents$text[i], "  ") else paste0("  ", ents$text[i]),
                              x = ents$ax[i], y = ents$ay[i],
                              z = ents$z[i], zscale = zs, relativez = FALSE,
                              textsize = label_size, alpha = 0,
                              freetype = FALSE, adjustvec = c(if (ents$left[i]) 1 else 0, 0.5),
                              textcolor = "black")
      members <- lab[lab$ent == ents$ent[i], ]
      ig <- rgl::par3d(ignoreExtent = TRUE)
      for (k in seq_len(nrow(members))) {
        # Tagged "textline" so rayshader's software snapshot renderer draws it
        # (it ignores untagged rgl lines)
        rgl::lines3d(
          cbind(c(members$mx[k], ents$ax[i]) - nrow(height_mat) / 2,
                c(members$h[k], ents$z[i] + 3) / zs,   # +3: snapshot text sits above its anchor
                c(members$my[k], ents$ay[i]) - ncol(height_mat) / 2),
          color = "black", lwd = 2, lit = FALSE, tag = "textline")
      }
      rgl::par3d(ignoreExtent = ig)
    }
  }

  if (!is.null(file)) {
    # rgl can't draw legends: save one as a separate file next to the snapshot.
    rayshader::render_snapshot(file, line_radius = 0.5)
    rgl::close3d()

    legend_gg <- ggplot(cell_stats,
                        aes(plant_complete_richness, plant_complete_richness,
                            colour = plant_complete_richness)) +
      geom_point(alpha = 0) +
      scale_color_richness(begin = AMANI_MAP_STYLE$richness_begin,
                           trans = "log10",
                           breaks = scales::breaks_log(),
                           name = "Plant\ncompleteness x richness") +
      theme_void() +
      theme(legend.text = element_text(size = 10),
            legend.title = element_text(size = 10))
    ggsave(sub("\\.png$", "_legend.png", file), legend_gg,
           width = 2.2, height = 4.5, dpi = 300, bg = "white")
  }
  # Labelled sites (rank(s), name, position in the image), for numbers and a
  # key drawn outside rayshader
  invisible(list(file = file,
                 sites = if (labels) dplyr::transmute(
                   ents, rank = ranks, img_x, img_y,
                   site_name = sub("^[0-9]+\\. ", "", name))))
}

# --- Site labels -------------------------------------------------------------------
#
# label_retained_cells() numbers (a) the top-ranked cell in each country and
# (b) the next `n_next` highest cells overall, and lists their names in a key
# beside the map. Cells are ranked among all retained cells (1 = highest) by
# retention_score = plant completeness x richness x number of organisms
# retaining the cell. Names come from RETAINED_CELL_SITES; cells not logged there are listed
# as "<country> (cell <id>)". Text is set in Arial (must be installed for the
# PNG/screen device; save PDFs with save_pub_fig() so the font is embedded).
#
#   fig_retained_cells_combined(retained_cells, plant_completeness_raw) |>
#     label_retained_cells(retained_cell_stats(retained_cells, plant_completeness_raw))

# Break a label into two lines at the word boundary nearest its midpoint.
.wrap_two_lines <- function(x) {
  vapply(x, function(s) {
    words <- strsplit(s, " ", fixed = TRUE)[[1]]
    if (length(words) < 2) return(s)
    cum <- cumsum(nchar(words) + 1)
    k <- which.min(abs(cum - sum(nchar(words) + 1) / 2))
    paste(paste(words[seq_len(k)], collapse = " "),
          paste(words[-seq_len(k)], collapse = " "), sep = "\n")
  }, character(1), USE.NAMES = FALSE)
}

# Cells to label: top cell per country + next n_next overall.
# rank_by: the cell_stats column to rank on (the 2D and 3D maps use different ones).
select_label_cells <- function(cell_stats, n_next = 8,
                               rank_by = "retention_score") {
  countries <- amani_country_borders() |>
    sf::st_transform(sf::st_crs(cell_stats)) |>
    dplyr::select(country = name)
  pts <- suppressWarnings(sf::st_point_on_surface(cell_stats)) |>
    sf::st_join(countries)

  d <- pts |>
    dplyr::filter(!is.na(.data[[rank_by]])) |>
    dplyr::mutate(rank = rank(-.data[[rank_by]], ties.method = "min"),
                  X = sf::st_coordinates(geometry)[, 1],
                  Y = sf::st_coordinates(geometry)[, 2]) |>
    sf::st_drop_geometry()

  country_top <- d |>
    dplyr::filter(!is.na(country)) |>
    dplyr::group_by(country) |>
    dplyr::slice_max(.data[[rank_by]], n = 1, with_ties = FALSE) |>
    dplyr::ungroup()
  next_top <- d |>
    dplyr::filter(!grid_id %in% country_top$grid_id) |>
    dplyr::arrange(rank) |>
    dplyr::slice_head(n = n_next)

  dplyr::bind_rows(dplyr::mutate(country_top, country_top = TRUE),
                   dplyr::mutate(next_top, country_top = FALSE)) |>
    dplyr::arrange(rank)
}

# Cells to label with their "rank. name" text (shared by the 2D and 3D maps).
.label_table <- function(cell_stats, n_next = 8, sites = RETAINED_CELL_SITES,
                         rank_by = "retention_score") {
  select_label_cells(cell_stats, n_next, rank_by) |>
    dplyr::left_join(dplyr::select(sites, grid_id, site_name), by = "grid_id") |>
    dplyr::mutate(
      site_name = dplyr::coalesce(site_name,
                                  paste0(country, " (cell ", grid_id, ")")),
      label = paste0(rank, ". ", .wrap_two_lines(site_name)))
}

# Numbered map + key: `plot` is a retained-cell map, returned as a patchwork.
label_retained_cells <- function(plot, cell_stats, n_next = 8,
                                 sites = RETAINED_CELL_SITES,
                                 family = AMANI_FONT,
                                 number_size = 2.6, key_size = 2.3,
                                 key_wrap = 40,          # characters per key line
                                 widths = c(2.15, 1)) {  # map : key
  lab <- .label_table(cell_stats, n_next, sites)
  map <- .number_sites(plot, lab, family, number_size)
  key_plot <- .site_key(
    lab, family, key_size, key_wrap,
    title = "Sites, ranked by plant completeness\nx richness x organisms retaining cell")

  map + key_plot +
    plot_layout(widths = widths) +
    plot_annotation(title = plot$labels$title, subtitle = plot$labels$subtitle,
                    theme = theme_amani_map())
}

# Rank numbers on a retained-cell map (`lab` from .label_table()), legends below.
.number_sites <- function(plot, lab, family = AMANI_FONT, number_size = 2.6,
                          bar_mm = 28) {
  # White halo instead of boxes, so the numbers hide as few cells as possible
  plot +
    ggrepel::geom_text_repel(
      data = lab, aes(X, Y, label = rank), family = family, fontface = "bold",
      size = number_size, colour = "black", bg.colour = "white", bg.r = 0.18,
      min.segment.length = 0, segment.size = 0.35,
      box.padding = 0.35, point.padding = 0, point.size = 0.5, max.overlaps = Inf,
      max.time = 5, max.iter = 1e5, seed = 13, inherit.aes = FALSE) +
    labs(title = NULL, subtitle = NULL) +
    guides(fill = guide_colourbar(theme = theme(
      legend.key.width = grid::unit(bar_mm, "mm")))) +
    theme(legend.position = "bottom")
}

# Key to the site numbers: one entry per row of `lab` (rank, site_name), long
# names wrapped at `wrap` characters, filled column by column. y counts text
# lines downwards.
.site_key <- function(lab, family = AMANI_FONT, size = 2.3, wrap = 40,
                      title = NULL, ncol = 1, rank_width = 0.09,
                      min_lines = 0) {   # leave room for this many lines, so that
                                         # keys of different length match
  key <- lab |>
    dplyr::mutate(name = stringr::str_wrap(site_name, wrap),
                  n_lines = stringr::str_count(name, "\n") + 1,
                  # columns balanced on lines of text, not on number of sites
                  col = pmin(floor((cumsum(n_lines) - n_lines) /
                                     (sum(n_lines) / ncol)), ncol - 1)) |>
    dplyr::mutate(.by = col, y = -(cumsum(n_lines + 0.55) - n_lines))
  y_low <- min(key$y - key$n_lines, -min_lines)
  col_step <- 1 + rank_width
  ggplot(key) +
    geom_text(aes(x = col * col_step, y = y, label = rank), hjust = 1, vjust = 1,
              family = family, fontface = "bold", size = size) +
    geom_text(aes(x = col * col_step + 0.04, y = y, label = name), hjust = 0, vjust = 1,
              family = family, size = size, lineheight = 0.95) +
    scale_x_continuous(limits = c(-rank_width, ncol * col_step - rank_width),
                       expand = c(0, 0)) +
    scale_y_continuous(limits = c(y_low, 0), expand = expansion(add = c(0.5, 0))) +
    coord_cartesian(clip = "off") +
    labs(title = title) +
    theme_void(base_family = family) +
    theme(plot.title = element_text(size = 7, face = "bold", hjust = 0,
                                    margin = margin(b = 3)))
}

# Parks, reserves and field stations at the highlighted grid cells.
#
# One row per grid_id (EPSG:3857 cells, ~22 km wide). Where a biological
# station sits inside a park/reserve the label names both ("Park - Station").
# Used by label_retained_cells(); cells without
# a row there fall back to "<country> (cell <id>)".
#
#   set         why the cell is logged
#                 richness_top  top plant completeness x richness cells
#                 country_top   highest-ranked cell in a country
#                 retained_top  most-retained cells (>= 5 organisms)
#                 low_plant     retained by >= 3 organisms but poor plant sampling
#   confidence  how the label was established
#                 user          confirmed by the user on satellite imagery
#                 high/medium/low  matched from coordinates + web/own knowledge, unchecked
#                 unidentified  no site identified yet
#
# Labels are cell-level best matches, not exhaustive lists of what a cell holds.

RETAINED_CELL_SITES <- tibble::tribble(
  ~grid_id, ~set,            ~site_name,                                                              ~confidence,
  # --- Top plant completeness x richness ---------------------------------------
  21604,    "richness_top",  "Saul, Parc amazonien de Guyane",                                        "medium",
  17793,    "richness_top",  "Yasuni National Park, Napo River / Pompeya road",                       "medium",
  17617,    "richness_top",  "Yasuni National Park - PUCE Yasuni Scientific Station",                 "high",
  6916,     "richness_top",  "Tambopata National Reserve - Explorer's Inn / Posada Amazonas",         "medium",
  15008,    "richness_top",  "Amacayacu National Park",                                               "medium",
  18322,    "richness_top",  "Cuyabeno Wildlife Reserve",                                             "medium",
  16292,    "richness_top",  "Rio Urubu State Forest",                                                "user",
  17442,    "richness_top",  "Waorani territory / Yasuni National Park",                              "user",
  17792,    "richness_top",  "Western Yasuni, Napo River lodges",                                     "user",
  7264,     "richness_top",  "Los Amigos Conservation Concession - CICRA Biological Station",         "high",
  16290,    "richness_top",  "Western BDFFP, BR-174 / Ramal do Rio Branquinho",                       "user",
  6724,     "richness_top",  "Machu Picchu Historic Sanctuary",                                       "user",
  15347,    "richness_top",  "Confluence of Amazon and Napo Rivers",                                  "user",
  16291,    "richness_top",  "BDFFP reserves",                                                        "user",
  14816,    "richness_top",  "Allpahuayo-Mishana National Reserve",                                   "user",
  15763,    "richness_top",  "Reserva Florestal Adolpho Ducke, Manaus",                               "high",
  14992,    "richness_top",  "Rio Nanay, west of Iquitos",                                            "medium",
  19076,    "richness_top",  "Cerro de la Neblina, Rio Baria base camp",                              "high",
  22981,    "richness_top",  "Kaieteur National Park, Kaieteur Falls",                                "high",
  22803,    "richness_top",  "Mount Wokomung",                                                        "high",
  7270,     "richness_top",  "Lago Sandoval / Inkaterra Guides Field Station",                        "medium",
  15762,    "richness_top",  "Western Manaus / Taruma",                                               "medium",
  11651,    "richness_top",  "Upper Jurua, Rio Moa / Rio Tejo",                                       "low",
  20451,    "richness_top",  "Raudal del Guayabero / Cerro Pinturas",                                 "medium",
  # --- Top cell in each remaining country ---------------------------------------------
  8692,     "country_top",   "Riberalta",                                                             "user",
  22457,    "country_top",   "Iwokrama Forest",                                                       "user",
  19952,    "country_top",   "San Carlos de Rio Negro",                                               "high",
  2191,     "country_top",   "Bosque de Helechos Gigantes",                                           "user",
  19640,    "country_top",   "Waiwoi Village, Rupununi",                                              "user",
  21766,    "country_top",   "Central Suriname Nature Reserve",                                       "user",
  19077,    "country_top",   "Cerro de la Neblina",                                                   "user",
  3062,     "country_top",   "Chapare, Villa Tunari / Miguelito road",                                "medium",
  2720,     "country_top",   "Buena Vista, Ichilo",                                                   "high",
  24041,    "country_top",   "Bartica / Kartabo Point",                                               "high",
  22651,    "country_top",   "Brownsberg Nature Park",                                                "high",
  23178,    "country_top",   "Zanderij / Colakreek",                                                  "high",
  # --- Most-retained cells ---------------------------------------------------------
  9975,     "retained_top",  "Cristalino State Park - Cristalino Jungle Lodge / RPPN",                "high",
  22489,    "retained_top",  "Kaw-Roura Marshland Reserve - Tresor Regional Nature Reserve",          "high",
  22664,    "retained_top",  "Montsinery, D5 road",                                                   "user",
  22839,    "retained_top",  "Montagne des Singes, Kourou",                                           "medium",
  7786,     "retained_top",  "Manu National Park - Cocha Cashu Biological Station",                   "high",
  14465,    "retained_top",  "Tamshiyacu-Tahuayo Regional Conservation Area",                         "medium",
  17435,    "retained_top",  "Jatun Sacha Biological Station, Napo River",                            "medium",
  17968,    "retained_top",  "Limoncocha Biological Reserve",                                         "medium",
  21959,    "retained_top",  "Nouragues Nature Reserve - Nouragues Research Station",                 "high",
  6906,     "retained_top",  "Manu Biolodge (Villa Carmen) / Amazonia Lodge",                         "high",
  17794,    "retained_top",  "Tiputini Biodiversity Station",                                         "high",
  6729,     "retained_top",  "Cock-of-the-Rock Lodge / San Pedro, Manu road",                         "high",
  20366,    "retained_top",  "Massif du Mitaraka",                                                    "high",
  14657,    "retained_top",  "Leticia",                                                               "medium",
  15007,    "retained_top",  "Puerto Narino / Amacayacu National Park",                               "high",
  # --- Retained but poorly sampled plants ----------------------------------------------
  21678,    "low_plant",     "Rio Guamal",                                                            "user",
  7259,     "low_plant",     "Amarakaeri Communal Reserve",                                           "user",
  7083,     "low_plant",     "Amarakaeri Communal Reserve (west)",                                    "user",
  7437,     "low_plant",     "Madre de Dios River lodges near Manu",                                  "user",
  7445,     "low_plant",     "Finca Las Piedras Research Station",                                    "user",
  9588,     "low_plant",     "Balneario Batistao",                                                    "user",
  19730,    "low_plant",     "Finca Bella Vista Eduardo Bravo, La Drymophila, El Cedral, Los Ariscos, Hostal de la Montana", "user",
  12862,    "low_plant",     "Rural area near Casa Alto Rioja",                                       "user",
  18673,    "low_plant",     "Colombia-Ecuador border (unidentified)",                                "unidentified"
)

# =============================================================================
# Retention violins (PhyloPic silhouettes)
# =============================================================================
# Silhouette UUIDs are hard-coded in pub_2_style.R so the figures render
# without network access. Credit the PhyloPic contributors in the caption:
#   rphylopic::get_attribution(uuid = unname(PHYLOPIC_UUIDS))

# Two-panel figure, no maps: (left) % of records / cells / species retained
# after filtering, (right) the raw number retained (log scale). Each organism
# is a PhyloPic silhouette coloured by taxon group, jittered horizontally
# within its measure; violins show the cross-organism distribution.
fig_sampling_retention <- function(pub,
                                   exclude = PUB_SETTINGS$exclude_sampling,
                                   jitter_width = 0.5,
                                   height_pct = 7,   # silhouette size, left panel
                                   height_log = .2,   # silhouette size, right (log) panel
                                   silhouette_alpha = 0.5,
                                   seed = 7406) {
  mapping <- tibble(organism = names(ORGANISM_PHYLOPIC),
                    sil_uuid = unname(PHYLOPIC_UUIDS[ORGANISM_PHYLOPIC]))

  ret <- pub$summary |>
    filter(!organism_dir %in% exclude) |>
    # Datasets with no cell filtering (e.g. birds_ranges) have no post-filter
    # section: everything is retained, so post = pre (100%)
    mutate(post_records = if_else(!filter_applied & is.na(post_records), pre_records, post_records),
           post_cells   = if_else(!filter_applied & is.na(post_cells),   pre_cells,   post_cells),
           post_species = if_else(!filter_applied & is.na(post_species), pre_species, post_species)) |>
    select(organism, starts_with("pre_"), starts_with("post_")) |>
    pivot_longer(-organism, names_to = c("stage", "metric"), names_sep = "_") |>
    pivot_wider(names_from = stage) |>
    mutate(metric = factor(metric, c("records", "cells", "species"),
                           c("Records", "Cells", "Species")),
           pct = 100 * post / pre) |>
    left_join(distinct(pub$organisms, organism, taxon_group), by = "organism") |>
    inner_join(mapping, by = "organism")

  # Fixed (not position_jitter) so the figure is identical every time it is drawn
  set.seed(seed)
  ret$jx <- as.numeric(ret$metric) + runif(nrow(ret), -jitter_width, jitter_width)

  panel <- function(y, ylab, log = FALSE, height) {
    # Violin fill matches the maps' land colour; silhouettes coloured by
    # taxon group (invertebrate / vertebrate) via the shared pub palette
    g <- ggplot(ret, aes(metric, {{ y }})) +
      geom_violin(fill = AMANI_MAP_STYLE$land_fill, colour = NA,
                  scale = "width", width = 0.8) +
      geom_phylopic(aes(x = jx, uuid = sil_uuid, colour = taxon_group),
                    height = height, alpha = silhouette_alpha) +
      scale_color_taxon(name = NULL) +
      labs(x = NULL, y = ylab) +
      theme_amani_pub()
    if (log) {
      # Axis on the right; minor ticks at 2x-9x each decade (classic log ticks).
      # Minor ticks are a guide option here, not a theme element (ggplot2 >= 4).
      g + scale_y_log10(
        position = "right",
        labels = scales::label_comma(),
        minor_breaks = function(lims) {
          decades <- floor(log10(lims[1])):ceiling(log10(lims[2]))
          as.vector(outer(2:9, 10^decades))
        },
        guide = guide_axis(minor.ticks = TRUE))
    } else {
      # Minor ticks every 5%
      g + scale_y_continuous(minor_breaks = function(lims) seq(0, 100, 5),
                             guide = guide_axis(minor.ticks = TRUE))
    }
  }

  # post == 0 (nothing retained) is drawn at 1 on the log panel
  panel(pct, "% retained", height = height_pct) +
    panel(pmax(post, 1), "Number retained (log)", log = TRUE, height = height_log) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
}

# Per-cell animal Chao1 completeness and species richness, before (all animal
# cells) vs after (cells retained by filtering). Two panels on linear scales,
# violins with scale = "width", and a PhyloPic silhouette above each
# organism's column instead of x-axis text. The two violins overlap at the
# same x position: the retained (After) violin behind, filled by taxon group,
# with the translucent grey Before violin in front so the retained-cell
# distribution reads through it.
fig_cell_distributions <- function(pub,
                                   cells = collect_cell_distributions(),
                                   exclude = PUB_SETTINGS$exclude_sampling,
                                   violin_width = 0.8,
                                   violin_alpha = 0.65,     # Before (front) transparency
                                   silhouette_alpha = 0.9,
                                   silhouette_height = 0.06,
                                   # TRUE: panels one above the other for a narrow
                                   # column, organism names once, cell counts
                                   # turned upright, no caption
                                   stacked = FALSE) {
  # Restrict to organisms in pub: their empty factor slots would otherwise
  # push the violins and top-axis silhouettes out of alignment.
  lvls <- organism_levels(pub)
  dist <- cells |>
    filter(!organism_dir %in% exclude) |>
    # Before = every animal cell; After = the retained subset
    (\(x) bind_rows(mutate(x, stage = "Before"),
                    mutate(filter(x, retained), stage = "After")))() |>
    mutate(stage = factor(stage, levels = c("Before", "After"))) |>
    pivot_longer(c(animal_completeness, animal_richness),
                 names_to = "variable", values_to = "value") |>
    filter(organism %in% lvls, !is.na(value)) |>
    left_join(distinct(pub$organisms, organism, taxon_group), by = "organism")

  # Column order: invertebrates left, vertebrates right; within each group,
  # taxonomic order from ORGANISM_TAXONOMY (Hymenoptera together, Lepidoptera
  # together, Holometabola contiguous, ...). Unclassified organisms go last
  # within their group, by descending gamma
  ord <- dist |>
    distinct(organism, taxon_group) |>
    mutate(tax_rank = match(organism, ORGANISM_TAXONOMY$organism),
           gamma = pub$summary$gamma_best[match(organism, pub$summary$organism)]) |>
    arrange(factor(taxon_group, levels = c("Invertebrates", "Vertebrates")),
            is.na(tax_rank), tax_rank, desc(gamma)) |>
    pull(organism)
  dist <- mutate(dist, organism = factor(organism, ord))

  # One silhouette per organism, placed above its violins on the top axis;
  # x maps to the same factor levels as the violins so the columns line up
  sils <- tibble(organism = levels(dist$organism)) |>
    mutate(sil_uuid = unname(PHYLOPIC_UUIDS[ORGANISM_PHYLOPIC[organism]])) |>
    left_join(distinct(pub$organisms, organism, taxon_group), by = "organism") |>
    filter(!is.na(sil_uuid)) |>
    mutate(organism = factor(organism, levels(dist$organism)))

  panel <- function(var, ylab, minor_breaks = NULL) {
    d <- filter(dist, variable == var)
    # Silhouettes sit at the top of the data range, inside the headroom the
    # y-scale expansion adds above it. geom_phylopic() heights are in native
    # axis units, so express the height as a fraction of the panel's y range
    # to keep silhouettes uniformly sized across panels
    ytop <- max(d$value)
    yrange <- diff(range(d$value))
    sil_height <- silhouette_height * yrange

    # N cells per column, stacked and centred under the violins: Before (all
    # cells) in grey on top, After (retained) beneath in the taxon-group
    # colour of the retained violin
    y_before <- min(d$value) - (if (stacked) 0.13 else 0.05) * yrange
    y_after  <- min(d$value) - (if (stacked) 0.33 else 0.10) * yrange
    n_angle  <- if (stacked) 90 else 0
    n_cells <- d |>
      count(organism, taxon_group, stage, name = "n") |>
      mutate(label = as.character(n))

    ggplot(d, aes(organism, value)) +
      geom_violin(data = filter(d, stage == "After"),
                  aes(fill = taxon_group), colour = NA,
                  scale = "width", width = violin_width) +
      geom_violin(data = filter(d, stage == "Before"),
                  fill = AMANI_STAGE_COLS[["Before"]], colour = NA,
                  alpha = violin_alpha, scale = "width", width = violin_width) +
      geom_phylopic(data = mutate(sils, .y = ytop),
                    aes(x = organism, y = .y, uuid = sil_uuid,
                        colour = taxon_group),
                    inherit.aes = FALSE, height = sil_height,
                    alpha = silhouette_alpha) +
      geom_text(data = filter(n_cells, stage == "Before"),
                aes(x = organism, y = y_before, label = label),
                inherit.aes = FALSE, size = 1.7, colour = "grey40", angle = n_angle) +
      geom_text(data = filter(n_cells, stage == "After"),
                aes(x = organism, y = y_after, label = label,
                    colour = taxon_group),
                inherit.aes = FALSE, size = 1.7, angle = n_angle) +
      scale_fill_taxon(name = NULL) +
      scale_color_taxon(name = NULL) +
      labs(x = NULL, y = ylab) +
      theme_amani_pub() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      scale_y_continuous(expand = expansion(mult = c(if (stacked) 0.08 else 0.15, 0.14)),
                         breaks = \(lims) (\(b) b[b >= 0])(scales::extended_breaks()(lims)),
                         minor_breaks = minor_breaks,
                         guide = guide_axis(minor.ticks = !is.null(minor_breaks)))
  }

  # Minor ticks every 5% of the completeness scale; richness left at defaults
  p_comp <- panel("animal_completeness", "Chao1 completeness per cell",
                  minor_breaks = \(lims) seq(0, 1, 0.05))
  p_rich <- panel("animal_richness", "Species richness per cell")

  if (stacked)
    return(p_comp + labs(y = "Chao1 completeness\nper cell") +
             theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
             p_rich + labs(y = "Species richness\nper cell") +
             plot_layout(ncol = 1, guides = "collect") &
             theme(legend.position = "bottom"))

  p_comp + p_rich +
    plot_layout(guides = "collect") +
    plot_annotation(
      caption = paste0(
        "Numbers under each column: grid cells before filtering",
        " (grey, all cells) and after (colour, retained cells).",
        # Figure 2 organisms that were never cell-filtered and so have no
        # per-cell sampling data (e.g. Birds: range maps, no records)
        if (length(no_cells <- setdiff(
              intersect(gamma_treemap_organisms(pub)$organism,
                        pub$summary$organism[!pub$summary$filter_applied]),
              levels(dist$organism))))
          paste0("\nNot shown (range-map data, no per-cell records or completeness): ",
                 paste(no_cells, collapse = ", "), ".")
        else "")) &
    theme(legend.position = "bottom")
}

# =============================================================================
# Figure 1 composite
# =============================================================================

# Crop the white margin off an RGB(A) image array, leaving `pad` pixels. The
# rows and columns kept are attached as attributes.
.crop_white <- function(img, pad = 10) {
  ink <- apply(img[, , 1:3] < 0.985, c(1, 2), any)
  rows <- range(which(rowSums(ink) > 0)); cols <- range(which(colSums(ink) > 0))
  rows <- c(max(rows[1] - pad, 1), min(rows[2] + pad, nrow(ink)))
  cols <- c(max(cols[1] - pad, 1), min(cols[2] + pad, ncol(ink)))
  structure(img[rows[1]:rows[2], cols[1]:cols[2], , drop = FALSE],
            rows = rows, cols = cols)
}

# 3D map as a ggplot: the rendered image, site numbers at the tops of their
# leader lines (`sites` from fig_retained_cells_3d()) and the colour legend
# beneath. The numbers are real text, so they stay sharp and editable.
.map_3d_panel <- function(png_file, cell_stats, sites, bar_mm = 22,
                          number_size = 2.1, family = AMANI_FONT) {
  full <- png::readPNG(png_file)
  img <- .crop_white(full)
  rows <- attr(img, "rows"); cols <- attr(img, "cols")
  sites <- dplyr::mutate(sites, x = img_x * ncol(full) - cols[1],
                         y = img_y * nrow(full) - (nrow(full) - rows[2]))
  w <- ncol(img); h <- nrow(img)
  ggplot(cell_stats, aes(w / 2, h / 2, colour = plant_complete_richness)) +
    geom_point(alpha = 0) +
    annotation_raster(img, 0, w, 0, h, interpolate = TRUE) +
    ggrepel::geom_text_repel(
      data = sites, aes(x, y, label = rank), inherit.aes = FALSE, family = family,
      fontface = "bold", size = number_size, bg.colour = "white", bg.r = 0.18,
      force = 0, nudge_y = 0.02 * h, min.segment.length = Inf, max.overlaps = Inf,
      seed = 13) +
    scale_color_richness(name = "Plant completeness x richness\n(column height = organisms retaining cell)",
                         begin = AMANI_MAP_STYLE$richness_begin, trans = "log10",
                         breaks = scales::breaks_log(4)) +
    coord_fixed(xlim = c(0, w), ylim = c(0, h), expand = FALSE, clip = "off") +
    guides(colour = guide_colourbar(theme = theme(
      legend.key.width = grid::unit(bar_mm, "mm")))) +
    theme_amani_map() +
    theme(legend.position = "bottom", legend.title.position = "top")
}

# Figure 1, 2 x 2: a (records, cells and species retained) | b (cells before and
# after filtering) over c (2D map) | d (3D map). Each map has its own site key
# because the two maps rank the sites differently. The 3D map is rendered again
# with numbers only: at half page width the names in the stand-alone image are
# too small to read. Sizes are set for a figure
# 183 mm wide and about 235 mm tall (see make_publication_figures()).
fig_sampling_composite <- function(pub, retained,
                                   raw_completeness = collect_plant_completeness_raw(),
                                   cells = collect_cell_distributions(),
                                   key_size = 1.8,      # 5 pt, Nature's minimum
                                   key_wrap = 38,
                                   heights = c(1, 1.15)) {
  stats <- retained_cell_stats(retained, raw_completeness)

  a <- fig_sampling_retention(pub, height_pct = 4, height_log = 0.13)
  b <- fig_cell_distributions(pub, cells = cells, stacked = TRUE,
                              silhouette_height = 0.08)

  lab <- .label_table(stats)
  map_2d <- .number_sites(fig_retained_cells_combined(retained, raw_completeness),
                          lab, number_size = 2.1, bar_mm = 18) +
    theme(legend.title.position = "top", panel.grid.major = element_blank())

  file_3d <- tempfile(fileext = ".png")
  on.exit(unlink(c(file_3d, sub("\\.png$", "_legend.png", file_3d))), add = TRUE)
  res_3d <- fig_retained_cells_3d(retained, raw_completeness, file = file_3d,
                                  labels = TRUE, label_text = FALSE)
  map_3d <- .map_3d_panel(file_3d, stats, res_3d$sites) +
    theme(panel.grid.major = element_blank())

  key <- function(lab, title, ...)
    .site_key(lab, size = key_size, wrap = key_wrap, ncol = 2, title = title,
              min_lines = 17, ...) +
      theme(plot.title = element_text(size = 5.5))
  with_key <- function(map, key) map / key + plot_layout(heights = c(1.9, 1))
  c <- with_key(map_2d, key(lab, "Sites ranked by plant completeness x richness x organisms retaining cell"))
  d <- with_key(map_3d, key(res_3d$sites, "Sites ranked by plant completeness x richness",
                            rank_width = 0.17))

  wrap_plots(tag_panel(a, "a"), tag_panel(b, "b"),
             tag_panel(c, "c"), tag_panel(d, "d"),
             ncol = 2, heights = heights)
}
