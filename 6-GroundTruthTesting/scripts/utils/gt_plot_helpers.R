# gt_plot_helpers.R — Stage 6: panel style of the step 5 effect figures
#
# The panel and layout code of 5-SensitivityTesting/scripts/8-PlotSignificantEffects.R
# and 9-PlotParameterEffects.R, copied here (not sourced, so the step 5 scripts
# stay untouched) so that the bird figures (07, 08, 09) are drawn exactly as the
# simulation figures: green (accurate) to red gradient, semi-transparent white
# grid over it, boxes with dashed median and thick mean, linear fit with grey
# band, grey points = underestimates, white = overestimates, circles = plant
# ranges not filled, triangles = filled; panel label with the bivariate test.
# Keep in step with the step 5 scripts when their style changes.
#
# One departure from step 5: the y axis is linear from -1 to 1 and logarithmic
# above 1 (gt_ytrans), as a few bird runs over-estimate richness several-fold
# and would otherwise flatten every other point. Only the drawing is on that
# scale: box quartiles, means, medians and linear fits are computed on the
# untransformed error and then drawn on the axis, and the panel statistics
# are those of the untransformed error.

suppressMessages({
  library(data.table)
  library(ggplot2)
  library(gridExtra)
  library(grid)
})

# ── Accuracy measures drawn (one figure version each) ───────────────────────────
gt_dv_versions <- list(
  surr_abs_prop_error     = list(col = "surr_abs_prop_error", signed = FALSE, sign_col = "surr_signed_prop_error",
                                 ylab = "Surrogate model\nAbsolute proportional error"),
  surr_signed_prop_error  = list(col = "surr_signed_prop_error", signed = TRUE, sign_col = "surr_signed_prop_error",
                                 ylab = "Surrogate model\nSigned proportional error"),
  total_abs_prop_error    = list(col = "total_abs_prop_error", signed = FALSE, sign_col = "total_signed_prop_error",
                                 ylab = "Surrogate + extension\nAbsolute proportional error"),
  total_signed_prop_error = list(col = "total_signed_prop_error", signed = TRUE, sign_col = "total_signed_prop_error",
                                 ylab = "Surrogate + extension\nSigned proportional error"))

# ── Style ───────────────────────────────────────────────────────────────────────
grad_cols <- c("#00ff2c", "#00fbff", "#9d01ff", "#ff0000")
grad_ramp <- c(colorRampPalette(grad_cols[1:2])(50), colorRampPalette(grad_cols[2:3])(100)[-1],
               colorRampPalette(grad_cols[3:4])(51)[-1])          # green (exact) -> red

#' Accuracy gradient behind a panel
#'
#' Unsigned: green at 0 to red at the top of the colour scale.
#' Signed: colour follows |error|, green at 0 and red at the largest |limit|.
#' Panels have their own y range (y_lim) but share the figure's colour scale
#' (g_lim), so a colour means the same error in every panel of a figure.
#'
#' @param y_lim Numeric length-2 y limits of the panel (plotted units).
#' @param signed Logical. Signed error axis.
#' @param g_lim Numeric length-2 limits the colour scale spans (plotted
#'   units); default y_lim.
#' @param n Integer. Raster resolution.
#' @return annotation_raster layer.
bg_layer <- function(y_lim, signed, g_lim = y_lim, n = 400) {
  ys  <- seq(y_lim[2], y_lim[1], length.out = n)              # raster row 1 = top
  mag <- if (signed) abs(ys) / max(abs(g_lim)) else (ys - g_lim[1]) / diff(g_lim)
  mag <- pmin(pmax(mag, 0), 1)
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
        plot.subtitle = element_text(hjust = 0.5, size = 11, colour = "grey25"),   # sim treatment name
        axis.title.x = element_text(size = 12), axis.title.y = element_blank(),
        axis.text = element_text(size = 8, colour = "grey40"),
        panel.grid = element_blank(),            # replaced by grid_layers() over the gradient
        legend.position = "none")

#' Subtitle under a panel title (blank line when none, so titles stay aligned)
#' @param spec One panel spec (optional field subtitle).
#' @return Character.
panel_subtitle <- function(spec) if (is.null(spec$subtitle)) " " else spec$subtitle

#' Semi-transparent white grid drawn as layers on top of the gradient
#' @param y_breaks Numeric. Major y breaks.
#' @param x_breaks Numeric or NULL. Major x breaks of a continuous x axis.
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

#' Y-axis transform: linear up to 1, natural log above (1 + log(y))
#'
#' Continuous with a continuous slope at 1, so the linear and log parts join
#' smoothly.
#' @param y Numeric (proportional error).
#' @return Numeric, the plotted position.
gt_ytrans <- function(y) {
  out <- y
  i <- which(y > 1)
  out[i] <- 1 + log(y[i])
  out
}

#' Inverse of gt_ytrans
#' @param t Numeric plotted position.
#' @return Numeric proportional error.
gt_yinv <- function(t) {
  out <- t
  i <- which(t > 1)
  out[i] <- exp(t[i] - 1)
  out
}

#' Y breaks (in plotted units) and their labels (in error units)
#' @param t_lim Numeric length-2 limits in plotted units.
#' @return list(breaks, labels).
gt_y_breaks <- function(t_lim) {
  if (t_lim[2] <= 1) {                       # all on the linear part: ordinary breaks
    raw <- inner_breaks(t_lim)
  } else {
    raw <- c(-1, -0.5, 0, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)
    in_lim <- function(r) r[gt_ytrans(r) >= t_lim[1] & gt_ytrans(r) <= t_lim[2]]
    raw <- in_lim(raw)
    if (length(raw) < 4) raw <- in_lim(sort(unique(c(raw, seq(-1, 1, by = 0.25), 1.5, 3))))
  }
  list(breaks = gt_ytrans(raw), labels = format(raw, trim = TRUE, drop0trailing = TRUE))
}

#' Breaks inside a range (the breaks ggplot would choose by default)
#' @param lim Numeric length-2 limits.
#' @return Numeric breaks within lim.
inner_breaks <- function(lim) {
  b <- scales::breaks_extended(n = 5)(lim)
  b[b >= lim[1] & b <= lim[2]]
}

#' Shared y limits of a figure (as the step 5 scripts), in plotted units
#' @param y_all Numeric. Every y value the figure shows (error units).
#' @param signed Logical.
#' @param top Numeric. Head room above the data (fraction).
#' @return Numeric length 2, on the gt_ytrans scale.
gt_y_limits <- function(y_all, signed, top = 0.18) {
  y_all <- gt_ytrans(y_all[is.finite(y_all)])
  if (signed) {
    span <- diff(range(y_all))
    c(min(y_all) - 0.04 * span, max(y_all) + top * span)
  } else c(0, max(y_all) * (1 + top))
}

#' Keep inputs run at every fill_plants level (and every x level)
#'
#' As pair_samples() of the step 5 scripts: each input contributes one row per
#' fill_plants level (by_x = FALSE) or per fill_plants x treatment level
#' (by_x = TRUE), so fill_plants is evenly represented in every panel.
#'
#' @param dd data.table with input_id, fill_plants and x.
#' @param by_x Logical. Also require every level of x. Default FALSE.
#' @param verbose Logical. Default TRUE.
#' @return Subset of dd.
gt_pair_samples <- function(dd, by_x = FALSE, verbose = TRUE) {
  dd <- copy(dd)[, combo_key := if (by_x) paste(fill_plants, x) else as.character(fill_plants)]
  n_need <- uniqueN(dd$combo_key)
  cover  <- dd[, .(n_combo = uniqueN(combo_key), n_row = .N), by = input_id]
  keep   <- cover[n_combo == n_need & n_row == n_need, input_id]
  out <- dd[input_id %in% keep][, combo_key := NULL]
  if (verbose) message("    [pair] ", length(keep), " of ", nrow(cover), " inputs kept; rows per fill_plants: ",
                       paste(names(table(out$fill_plants)), table(out$fill_plants), sep = " = ", collapse = ", "))
  out
}

#' One panel: box plot (categorical x), linear fit (continuous x) or a text note
#'
#' @param spec Panel spec: dd (data.table with x and the DV columns), type
#'   ("num", "cat" or "note"), title, subtitle, xlab, x_breaks, x_labels, x_ref,
#'   text (note panels).
#' @param key Panel name (for the stats table).
#' @param ctx List: dv, y_col, sign_col, signed, g_lim (the figure-wide colour
#'   scale, gt_y_limits() of every value in the figure) and optional y_top
#'   (head room of the panel's own y range, default 0.18).
#' @return list(plot, stats); stats is NULL for a note panel or empty data.
gt_make_panel <- function(spec, key, ctx) {
  note_panel <- function(text) {
    p <- ggplot() + annotate("text", x = 0.5, y = 0.5, label = text, size = 3.8, colour = "grey30", lineheight = 1) +
      scale_x_continuous(limits = c(0, 1)) + scale_y_continuous(limits = c(0, 1)) +
      labs(title = spec$title, subtitle = panel_subtitle(spec), x = " ") + panel_theme +
      theme(axis.text = element_blank())
    list(plot = p, stats = NULL)
  }
  if (spec$type == "note") return(note_panel(spec$text))
  dd <- copy(spec$dd)[!is.na(x) & is.finite(get(ctx$y_col))]
  if (nrow(dd) < 3) return(note_panel("Too few runs\nwith a result"))
  dd[, y := as.numeric(get(ctx$y_col))]
  dd[, y_plot := gt_ytrans(y)]
  dd[, direction := factor(fifelse(get(ctx$sign_col) < 0, "under", "over"), levels = c("under", "over"))]
  dd[, fp_run := as.character(fill_plants)]
  # the panel's own y range (0, or -1 .. 0 for signed error, always in view)
  y_lim <- gt_y_limits(c(dd$y, 0), ctx$signed, top = if (is.null(ctx$y_top)) 0.18 else ctx$y_top)
  y_ax <- gt_y_breaks(y_lim)
  y_br <- y_ax$breaks
  base <- list(bg_layer(y_lim, ctx$signed, ctx$g_lim))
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
    x_br  <- if (is.null(spec$x_breaks)) inner_breaks(x_lim) else spec$x_breaks[spec$x_breaks >= x_lim[1] & spec$x_breaks <= x_lim[2]]
    x_lb  <- if (is.null(spec$x_labels)) waiver() else spec$x_labels[spec$x_breaks >= x_lim[1] & spec$x_breaks <= x_lim[2]]
    # linear fit and 95% band on the error scale, drawn on the plotted scale
    fit <- lm(y ~ x, data = dd)
    nd  <- data.table(x = seq(min(dd$x), max(dd$x), length.out = 200))
    pr  <- predict(fit, newdata = nd, interval = "confidence")
    nd[, `:=`(fit = gt_ytrans(pr[, "fit"]), lwr = gt_ytrans(pr[, "lwr"]), upr = gt_ytrans(pr[, "upr"]))]
    p <- ggplot(dd, aes(x, y_plot)) + base + grid_layers(y_br, x_br)
    if (ctx$signed) p <- p + geom_hline(yintercept = 0, linetype = "dashed", colour = "grey20", linewidth = 0.5)
    if (!is.null(spec$x_ref)) p <- p + geom_vline(xintercept = spec$x_ref, linetype = "dashed",
                                                  colour = "grey20", linewidth = 0.5)
    p <- p +
      geom_ribbon(data = nd, aes(x = x, ymin = lwr, ymax = upr), inherit.aes = FALSE, fill = "grey40", alpha = 0.35) +
      geom_line(data = nd, aes(x = x, y = fit), inherit.aes = FALSE, colour = "black", linewidth = 0.7) +
      geom_point(aes(fill = direction, shape = fp_run), colour = "grey15", size = 1.8, alpha = 0.85) +
      scale_x_continuous(breaks = x_br, labels = x_lb) +
      coord_cartesian(xlim = x_lim, ylim = y_lim, expand = FALSE)
  } else {
    dd[, x := droplevels(as.factor(x))]
    an  <- anova(lm(y ~ x, data = dd))
    eta <- an[["Sum Sq"]][1] / sum(an[["Sum Sq"]])
    st  <- data.table(dv = ctx$dv, panel = key, type = "anova", n = nrow(dd), fill_plants = fp_lab,
                      eta2 = eta, F_value = an[["F value"]][1], p_value = an[["Pr(>F)"]][1],
                      slope = NA_real_, r2 = NA_real_)
    lab <- sprintf("eta2 = %.3f,  p = %s  |  n = %d", eta, format.pval(an[["Pr(>F)"]][1], digits = 2), nrow(dd))
    # box statistics on the error scale (as geom_boxplot: type-7 quartiles,
    # whiskers to the furthest point within 1.5 IQR), drawn on the plotted scale
    bx <- dd[, {
      q <- quantile(y, c(0.25, 0.5, 0.75), names = FALSE)
      iqr <- q[3] - q[1]
      .(lower = q[1], middle = q[2], upper = q[3], mean = mean(y),
        ymin = min(y[y >= q[1] - 1.5 * iqr]), ymax = max(y[y <= q[3] + 1.5 * iqr]))
    }, by = x]
    for (col in c("lower", "middle", "upper", "mean", "ymin", "ymax")) set(bx, j = col, value = gt_ytrans(bx[[col]]))
    p <- ggplot(dd, aes(x, y_plot)) + base + grid_layers(y_br)
    if (ctx$signed) p <- p + geom_hline(yintercept = 0, linetype = "dashed", colour = "grey20", linewidth = 0.5)
    p <- p +
      geom_boxplot(data = bx, aes(x = x, lower = lower, middle = middle, upper = upper, ymin = ymin, ymax = ymax),
                   inherit.aes = FALSE, stat = "identity", fill = "white", colour = "grey20", width = 0.6, fatten = 0) +
      geom_crossbar(data = bx, aes(x = x, y = middle, ymin = middle, ymax = middle), inherit.aes = FALSE,
                    width = 0.6, linetype = "dashed", linewidth = 0.6, fatten = 1) +
      geom_crossbar(data = bx, aes(x = x, y = mean, ymin = mean, ymax = mean), inherit.aes = FALSE,
                    width = 0.3, linewidth = 1.1, fatten = 1) +
      geom_jitter(aes(fill = direction, shape = fp_run), colour = "grey15", width = 0.15, height = 0,
                  size = 1.6, alpha = 0.85) +
      coord_cartesian(xlim = c(0.4, nlevels(dd$x) + 0.6), ylim = y_lim, expand = FALSE)
  }
  p <- p + annotate("label", x = -Inf, y = Inf, hjust = 0, vjust = 1, size = 2.4, label.size = 0,
                    fill = adjustcolor("white", 0.6), label = lab) +
    dir_fill + fp_shape + scale_y_continuous(breaks = y_br, labels = y_ax$labels) +
    labs(title = spec$title, subtitle = panel_subtitle(spec), x = spec$xlab) + panel_theme
  list(plot = p, stats = st)
}

#' Legend (direction + plant filling) as a grob, for a free panel slot
#' @param text_size Numeric. Legend text size.
#' @return grob.
gt_legend_grob <- function(text_size = 12) {
  leg_dat <- data.frame(x = 1:2, y = 1, direction = factor(c("under", "over"), levels = c("under", "over")),
                        fp_run = c("FALSE", "TRUE"))
  leg_plot <- ggplot(leg_dat, aes(x, y, fill = direction, shape = fp_run)) +
    geom_point(size = 5, stroke = 1.2) + dir_fill + fp_shape +
    guides(fill  = guide_legend(order = 1, override.aes = list(shape = 21, size = 5)),
           shape = guide_legend(order = 2, override.aes = list(fill = "grey70", size = 4))) +
    theme_void() + theme(legend.position = "bottom", legend.direction = "vertical", legend.box = "vertical",
                         legend.text = element_text(face = "bold", size = text_size))
  leg_gt <- ggplotGrob(leg_plot)
  leg_i  <- which(grepl("guide-box", leg_gt$layout$name) &
                    !vapply(leg_gt$grobs, inherits, logical(1), "zeroGrob"))[1]
  leg_gt$grobs[[leg_i]]
}

#' Save a grid figure as PNG (150 dpi), PDF and SVG
#' @param fig Grob.
#' @param stem File path without extension.
#' @param w,h Size in inches.
gt_save_figure <- function(fig, stem, w, h) {
  skipped <- character(0)
  for (ext in c("png", "pdf", "svg")) {
    f <- paste0(stem, ".", ext)
    ok <- tryCatch({
      switch(ext,
             png = png(f, width = w, height = h, units = "in", res = 150),
             pdf = cairo_pdf(f, width = w, height = h),
             svg = svglite::svglite(f, width = w, height = h))
      TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (!ok) { skipped <- c(skipped, ext); next }   # e.g. the file is open in a viewer
    grid.newpage(); grid.draw(fig); invisible(dev.off())
  }
  message("  wrote ", stem, " (", paste(setdiff(c("png", "pdf", "svg"), skipped), collapse = ", "), ")")
  if (length(skipped)) warning("could not write ", stem, ".", paste(skipped, collapse = "/."),
                               " (open in another program?); left unchanged", call. = FALSE)
}

#' Lay out sections of two 2 x 2 blocks (8-PlotSignificantEffects.R layout)
#'
#' @param g Named list of grobs (panel keys and "legend_note").
#' @param sections List of sections: head_left / head_right (one title per
#'   block) or head (one title across the row); left and right = slot names, read
#'   row by row, two per row.
#' @param ylab Y-axis label (left of every row).
#' @return list(fig, w, h).
gt_layout_blocks <- function(g, sections, ylab) {
  ylab_g <- textGrob(ylab, rot = 90, gp = gpar(fontsize = 15, lineheight = 0.95))
  sep    <- linesGrob(x = unit(c(0.5, 0.5), "npc"), y = unit(c(0.03, 0.97), "npc"),
                      gp = gpar(col = "grey60", lwd = 1.2))
  widths <- unit.c(unit(1.3, "cm"), unit(c(1, 1), "null"), unit(0.7, "cm"), unit(c(1, 1), "null"))
  make_row <- function(left2, right2, split = TRUE) {
    arrangeGrob(grobs = c(list(ylab_g), g[left2], list(if (split) sep else nullGrob()), g[right2]),
                nrow = 1, widths = widths)
  }
  head_gp <- gpar(fontsize = 17, fontface = "bold", col = "grey20")
  make_header <- function(sec) {
    if (!is.null(sec$head)) {
      return(arrangeGrob(nullGrob(), textGrob(sec$head, gp = head_gp), nrow = 1,
                         widths = unit.c(unit(1.3, "cm"), unit(1, "null"))))
    }
    arrangeGrob(grobs = list(nullGrob(), textGrob(sec$head_left, gp = head_gp), nullGrob(),
                             textGrob(sec$head_right, gp = head_gp)),
                nrow = 1, widths = unit.c(unit(1.3, "cm"), unit(2, "null"), unit(0.7, "cm"), unit(2, "null")))
  }
  sec_rows <- vapply(sections, function(sec) length(sec$left) / 2, numeric(1))
  rows <- unlist(lapply(sections, function(sec) {
    c(list(make_header(sec)),
      lapply(seq_len(length(sec$left) / 2), function(r) {
        k <- (2 * r - 1):(2 * r)
        make_row(sec$left[k], sec$right[k], split = is.null(sec$head))
      }))
  }), recursive = FALSE)
  fig <- arrangeGrob(grobs = rows, ncol = 1,
                     heights = do.call(unit.c, lapply(sec_rows, function(n_r)
                       unit.c(unit(0.9, "cm"), unit(rep(4.4, n_r), "null")))))
  list(fig = fig, w = (1.3 + 0.7) / 2.54 + 4 * 3.8, h = sum(0.9 / 2.54 + 4.4 * sec_rows))
}

#' Lay out rows of four slots, each with a header (9-PlotParameterEffects.R layout)
#'
#' @param g List of grobs, 4 per row.
#' @param row_heads Character. One header per row.
#' @param ylab Y-axis label.
#' @return list(fig, w, h).
gt_layout_rows <- function(g, row_heads, ylab) {
  head_gp <- gpar(fontsize = 15, fontface = "bold", col = "grey20")
  row_grobs <- lapply(seq_along(row_heads), function(k) {
    ylab_g <- textGrob(ylab, rot = 90, gp = gpar(fontsize = 15, lineheight = 0.95))
    arrangeGrob(textGrob(row_heads[k], gp = head_gp),
                arrangeGrob(grobs = c(list(ylab_g), g[(4 * k - 3):(4 * k)]), nrow = 1,
                            widths = unit.c(unit(1.3, "cm"), rep(unit(1, "null"), 4))),
                ncol = 1, heights = unit.c(unit(0.8, "cm"), unit(1, "null")))
  })
  n_r <- length(row_heads)
  list(fig = arrangeGrob(grobs = row_grobs, ncol = 1),
       w = 1.3 / 2.54 + 4 * 4.2, h = n_r * (4.5 + 0.8 / 2.54))
}
