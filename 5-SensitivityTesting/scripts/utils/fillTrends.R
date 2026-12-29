# fillTrends.R — separate models for unfilled and filled plant ranges in one panel
#
# Shared by the accuracy figures: 8-PlotSignificantEffects.R,
# 9-PlotParameterEffects.R (simulations) and, through gt_plot_helpers.R, the bird
# figures of 6-GroundTruthTesting (07, 08).
#
# The sampling extension model is fitted separately for fill_plants FALSE and TRUE
# (7-PredictiveModel.R), so every panel does the same: one linear fit (or one
# one-way ANOVA with its own boxes) per level, each with its own statistics.
#   unfilled  white line edged in black, circles
#   filled    black line edged in white, triangles
# Signed figures also colour the points white (unfilled) and black (filled).
#
# Panel data need the columns x, y and fp_run ("FALSE" / "TRUE").

fp_labels <- c("FALSE" = "Plant ranges not filled", "TRUE" = "Plant ranges filled")
fp_short  <- c("FALSE" = "Not filled", "TRUE" = "Filled", "FALSE+TRUE" = "All")
fp_line   <- c("FALSE" = "white", "TRUE" = "black")            # line colour
fp_edge   <- c("FALSE" = "black", "TRUE" = "white")            # edge of the line
fp_shape  <- scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 24), labels = fp_labels,
                                name = NULL, drop = FALSE)
# Same name and labels as fp_shape = one shared legend
fp_fill   <- scale_fill_manual(values = fp_line, labels = fp_labels, name = NULL, drop = FALSE)
dir_fill  <- scale_fill_manual(values = c(under = "grey45", over = "white"),
                               labels = c(under = "Under-estimated gamma richness",
                                          over = "Over-estimated gamma richness"),
                               name = NULL, drop = FALSE)

#' Point colours: fill_plants on a signed axis, direction of the error otherwise
#'
#' @param signed Logical. Signed error axis.
#' @return list(var = column mapped to fill, scales = fill and outline scales).
#'   Black points get a light outline, so overlapping ones stay countable.
point_fill <- function(signed) {
  edge <- if (signed) c("FALSE" = "grey15", "TRUE" = "grey80") else c("FALSE" = "grey15", "TRUE" = "grey15")
  list(var = if (signed) "fp_run" else "direction",
       scales = list(if (signed) fp_fill else dir_fill, scale_colour_manual(values = edge, guide = "none")))
}

#' TRUE when the x categories are themselves fill_plants settings
#' @param dd Panel data.
fill_is_x <- function(dd) uniqueN(dd$fp_run) > 1 && dd[, uniqueN(fp_run), by = x][, all(V1 == 1)]

#' Statistics of a panel, one model per fill_plants level
#'
#' Where the x categories are fill_plants settings (range-filling panels) the
#' test over all categories is kept as well, as it is the only one that compares
#' filled with unfilled.
#'
#' @param dd Panel data (x numeric for type "num", factor for "cat").
#' @param type "num" (linear fit) or "cat" (one-way ANOVA).
#' @param dv,key Names for the stats table.
#' @return list(stats = data.table, one row per model; label = panel text).
fill_stats <- function(dd, type, dv, key) {
  one <- function(d, fp) {
    if (type == "num") {
      if (nrow(d) < 3 || uniqueN(d$x) < 2) return(NULL)
      sm <- summary(lm(y ~ x, data = d))
      return(data.table(dv = dv, panel = key, type = "lm", n = nrow(d), fill_plants = fp,
                        eta2 = sm$r.squared, F_value = sm$fstatistic[[1]], p_value = coef(sm)[2, 4],
                        slope = coef(sm)[2, 1], r2 = sm$r.squared))
    }
    d <- copy(d)[, x := droplevels(as.factor(x))]
    if (nlevels(d$x) < 2 || nrow(d) <= nlevels(d$x)) return(NULL)
    an <- anova(lm(y ~ x, data = d))
    data.table(dv = dv, panel = key, type = "anova", n = nrow(d), fill_plants = fp,
               eta2 = an[["Sum Sq"]][1] / sum(an[["Sum Sq"]]), F_value = an[["F value"]][1],
               p_value = an[["Pr(>F)"]][1], slope = NA_real_, r2 = NA_real_)
  }
  st <- rbindlist(c(if (type == "cat" && fill_is_x(dd)) list(one(dd, "FALSE+TRUE")),
                    lapply(sort(unique(dd$fp_run)), function(fp) one(dd[fp_run == fp], fp))))
  if (!nrow(st)) return(list(stats = NULL, label = "too few runs for a test"))
  p_txt <- vapply(st$p_value, function(p) if (is.na(p)) "NA" else if (p < 2e-16) "< 2e-16" else paste("=", format(p, digits = 2)), "")
  lab <- if (type == "num") sprintf("%s: slope = %s,  R2 = %.3f,  p %s,  n = %d", fp_short[st$fill_plants],
                                    signif(st$slope, 3), st$r2, p_txt, st$n) else
    sprintf("%s: eta2 = %.3f,  p %s,  n = %d", fp_short[st$fill_plants], st$eta2, p_txt, st$n)
  list(stats = st, label = paste(lab, collapse = "\n"))
}

#' Linear fit and 95% band of each fill_plants level
#'
#' Fitted on y as given; ytrans only moves the drawing to a transformed axis.
#' @param dd Panel data.
#' @param ytrans Function applied to the fitted values. Default none.
#' @return list(band = layers to draw below the points, line = layers above).
trend_layers <- function(dd, ytrans = identity) {
  nd <- rbindlist(lapply(sort(unique(dd$fp_run)), function(fp) {
    d <- dd[fp_run == fp]
    if (nrow(d) < 3 || uniqueN(d$x) < 2) return(NULL)
    g  <- data.table(x = seq(min(d$x), max(d$x), length.out = 200))
    pr <- predict(lm(y ~ x, data = d), newdata = g, interval = "confidence")
    g[, `:=`(fp_run = fp, fit = ytrans(pr[, "fit"]), lwr = ytrans(pr[, "lwr"]), upr = ytrans(pr[, "upr"]))]
  }))
  if (!nrow(nd)) return(list(band = NULL, line = NULL))
  per_level <- function(f) unlist(lapply(unique(nd$fp_run), function(fp) f(nd[fp_run == fp], fp)), recursive = FALSE)
  list(band = per_level(function(g, fp) list(
         geom_ribbon(data = g, aes(x = x, ymin = lwr, ymax = upr), inherit.aes = FALSE,
                     fill = fp_line[[fp]], alpha = if (fp == "TRUE") 0.25 else 0.45))),
       line = per_level(function(g, fp) list(
         geom_line(data = g, aes(x = x, y = fit), inherit.aes = FALSE, colour = fp_edge[[fp]], linewidth = 1.9),
         geom_line(data = g, aes(x = x, y = fit), inherit.aes = FALSE, colour = fp_line[[fp]], linewidth = 1))))
}

#' Boxes and points of a categorical panel, side by side per fill_plants level
#'
#' Unfilled left, filled right; one box per category where the categories are
#' fill_plants settings themselves. Box statistics (type-7 quartiles, whiskers
#' to the furthest point within 1.5 IQR, dashed median, thick mean) are computed
#' on y and drawn through ytrans.
#' @param dd Panel data (x factor); y_plot is used for the points.
#' @param pf Output of point_fill().
#' @param ytrans As trend_layers().
#' @param size,alpha Point size and opacity.
#' @return List of layers.
box_layers <- function(dd, pf, ytrans = identity, size = 1.6, alpha = 0.85) {
  bx <- dd[, {
    q <- quantile(y, c(0.25, 0.5, 0.75), names = FALSE)
    iqr <- q[3] - q[1]
    .(lower = q[1], middle = q[2], upper = q[3], mean = mean(y),
      ymin = min(y[y >= q[1] - 1.5 * iqr]), ymax = max(y[y <= q[3] + 1.5 * iqr]))
  }, by = .(x, fp_run)]
  for (col in c("lower", "middle", "upper", "mean", "ymin", "ymax")) set(bx, j = col, value = ytrans(bx[[col]]))
  shift <- if (uniqueN(dd$fp_run) > 1 && !fill_is_x(dd)) c("FALSE" = -0.21, "TRUE" = 0.21) else c("FALSE" = 0, "TRUE" = 0)
  w <- if (any(shift != 0)) 0.38 else 0.6
  bx[, x_pos := as.integer(x) + shift[fp_run]]
  pts <- copy(dd)[, x_pos := as.integer(x) + shift[fp_run]]
  list(geom_boxplot(data = bx, aes(x = x_pos, lower = lower, middle = middle, upper = upper, ymin = ymin, ymax = ymax,
                                   group = x_pos), inherit.aes = FALSE, stat = "identity", fill = "white",
                    colour = "grey20", width = w, fatten = 0),
       geom_jitter(data = pts, aes(x = x_pos, y = y_plot, fill = .data[[pf$var]], shape = fp_run, colour = fp_run),
                   inherit.aes = FALSE, width = w / 4, height = 0, size = size, stroke = 0.4, alpha = alpha),
       geom_segment(data = bx, aes(x = x_pos - w / 2, xend = x_pos + w / 2, y = middle, yend = middle),
                    inherit.aes = FALSE, linetype = "dashed", linewidth = 0.7),
       geom_segment(data = bx, aes(x = x_pos - w / 4, xend = x_pos + w / 4, y = mean, yend = mean),
                    inherit.aes = FALSE, colour = "white", linewidth = 2.2),
       geom_segment(data = bx, aes(x = x_pos - w / 4, xend = x_pos + w / 4, y = mean, yend = mean),
                    inherit.aes = FALSE, linewidth = 1.3))
}

#' Legend key: the trend line of a fill_plants level with its point on top
draw_key_trend <- function(data, params, size) {
  fp <- if (data$shape %in% 24) "TRUE" else "FALSE"
  seg <- function(col, lwd) segmentsGrob(0.02, 0.5, 0.98, 0.5, gp = gpar(col = col, lwd = lwd, lineend = "butt"))
  grobTree(seg(fp_edge[[fp]], 7), if (fp == "TRUE") nullGrob() else seg("black", 6), seg(fp_line[[fp]], 3.5),
           draw_key_point(data, params, size))
}

#' Plot carrying the legend of a figure (points and trend lines)
#'
#' @param signed Logical. Signed figure: one legend (plant filling). Otherwise
#'   direction of the error plus plant filling.
#' @return ggplot; the caller adds the theme and takes the guide box.
fill_legend_plot <- function(signed) {
  leg_dat <- data.frame(x = 1:2, y = 1, direction = factor(c("under", "over"), levels = c("under", "over")),
                        fp_run = c("FALSE", "TRUE"))
  p <- ggplot(leg_dat, aes(x, y))
  if (signed) {
    p + geom_point(aes(fill = fp_run, shape = fp_run), size = 4, stroke = 1, key_glyph = draw_key_trend) + fp_fill + fp_shape
  } else {
    p + geom_point(aes(fill = direction), shape = 21, size = 5, stroke = 1.2, show.legend = c(fill = TRUE, shape = FALSE)) +
      geom_point(aes(shape = fp_run), fill = "grey70", size = 4, stroke = 1, key_glyph = draw_key_trend,
                 show.legend = c(fill = FALSE, shape = TRUE)) + dir_fill + fp_shape +
      guides(fill = guide_legend(order = 1), shape = guide_legend(order = 2))
  }
}
