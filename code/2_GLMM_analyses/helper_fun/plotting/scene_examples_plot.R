# helper_fun/plotting/scene_examples_plot.R
#
# Figure S7: example scenes, fixation density and the model's prediction.
#
# A montage of photographs and maps rather than a chart, so it is drawn with grid
# directly: one row per scene and seven panels per row. Every image is resampled
# to the pixel size of its panel in the output file before it is drawn, so the
# result does not depend on how a device or viewer scales images, and the PDF
# stays small. Downsampling averages the source pixels each output pixel covers;
# the 40 px density and model maps are interpolated bilinearly.


#' Resampling weights along one axis
#'
#' Maps `n_in` cells onto `n_out` cells. Downsampling averages the input cells
#' each output cell covers; upsampling interpolates linearly between cell centers
#' and holds the edge values.
#'
#' @return A sparse `n_out` x `n_in` matrix whose rows sum to 1.
resample_weights <- function(n_in, n_out) {
  if (n_out >= n_in) {
    pos <- pmin(pmax((seq_len(n_out) - 0.5) * n_in / n_out + 0.5, 1), n_in)
    i0 <- floor(pos)
    f <- pos - i0
    return(Matrix::sparseMatrix(i = rep(seq_len(n_out), 2),
                                j = c(i0, pmin(i0 + 1, n_in)),
                                x = c(1 - f, f), dims = c(n_out, n_in)))
  }
  edges <- seq(0, n_in, length.out = n_out + 1)
  cells <- lapply(seq_len(n_out), function(k)
    (floor(edges[k]) + 1):ceiling(edges[k + 1]))
  overlap <- unlist(lapply(seq_len(n_out), function(k) {
    cc <- cells[[k]]
    (pmin(edges[k + 1], cc) - pmax(edges[k], cc - 1)) / (edges[k + 1] - edges[k])
  }))
  Matrix::sparseMatrix(i = rep(seq_len(n_out), lengths(cells)), j = unlist(cells),
                       x = overlap, dims = c(n_out, n_in))
}

resample_matrix <- function(m, n_row, n_col) {
  as.matrix(resample_weights(nrow(m), n_row) %*% m %*%
              Matrix::t(resample_weights(ncol(m), n_col)))
}


#' A map on the magma scale, from its own minimum to its maximum
#'
#' The range is that of the map before resampling, and each value selects one of
#' 256 colors, as a color-mapped image does in matplotlib.
magma_raster <- function(m, n_row, n_col) {
  rng <- range(m, finite = TRUE)
  x <- resample_matrix(m, n_row, n_col)
  x <- if (diff(rng) > 0) (x - rng[1]) / diff(rng) else x * 0
  lut <- viridisLite::magma(256)
  # Resampling can leave a value a rounding error below 0; index 0 would drop that pixel
  as.raster(matrix(lut[pmax(pmin(floor(x * 256), 255), 0) + 1], nrow = n_row))
}

photo_raster <- function(a, n_row, n_col) {
  ch <- lapply(1:3, function(k)
    pmin(pmax(resample_matrix(a[, , k], n_row, n_col), 0), 255))
  as.raster(matrix(grDevices::rgb(ch[[1]], ch[[2]], ch[[3]], maxColorValue = 255),
                   nrow = n_row))
}


#' Figure S7 as a grid graphics object
#'
#' Each row is one scene: the photograph with both animals' fixations, the
#' meaning and salience maps at native resolution, and for each animal its
#' fixation density beside the map the model predicts, labeled with the
#' correlation between the two.
#'
#' Layout: seven equal columns across 98% of the width with gaps of 5% of a
#' column, rows separated by 6% of their height, and a 0.26 inch header for the
#' column titles.
#'
#' @param rows One list per scene with `photo` (RGB array), `meaning` and
#'   `salience` (native maps) and `monkeys`: per animal, `fixations` (x, y),
#'   `density` and `model` (maps on the density-map grid) and `r`.
#' @param fix_colors Fixation marker color per animal, named as `monkeys`.
#' @param dpi Resolution the images are resampled to: that of the output file.
#' @param width_mm Figure width.
#'
#' @return A gTree, with the figure height in mm as attribute "height_mm".
plot_scene_examples <- function(rows, fix_colors, dpi, width_mm = 180) {

  n <- length(rows)
  monkeys <- names(rows[[1]]$monkeys)
  img_w <- dim(rows[[1]]$photo)[2]
  img_h <- dim(rows[[1]]$photo)[1]

  # ---- geometry, in mm from the bottom left ----
  left <- 0.015 * width_mm
  right <- 0.005 * width_mm
  col_w <- (width_mm - left - right) / (7 + 6 * 0.05)
  row_h <- col_w * img_h / img_w
  head <- 0.26 * 25.4
  height_mm <- n * row_h + (n - 1) * 0.06 * row_h + head
  # the rows fill the space between the header and a bottom margin of 0.6% of
  # the height; each image keeps its 4:3 shape, centered in its column
  cell_h <- (height_mm - head - 0.006 * height_mm) / (n + (n - 1) * 0.06)
  pan_h <- cell_h
  pan_w <- cell_h * img_w / img_h
  x_mid <- left + col_w / 2 + (0:6) * col_w * 1.05
  y_top <- height_mm - head - (seq_len(n) - 1) * cell_h * 1.06
  px_w <- round(pan_w / 25.4 * dpi)
  px_h <- round(pan_h / 25.4 * dpi)

  font <- function(size, col = "#333333")
    grid::gpar(fontfamily = "Arial", fontsize = size, col = col)
  base_pt <- 7

  panel <- function(img, col, row, ...) {
    vp <- grid::viewport(x = grid::unit(x_mid[col], "mm"),
                         y = grid::unit(y_top[row] - pan_h / 2, "mm"),
                         width = grid::unit(pan_w, "mm"),
                         height = grid::unit(pan_h, "mm"),
                         xscale = c(-0.5, img_w - 0.5), yscale = c(img_h - 0.5, -0.5))
    grid::gTree(children = grid::gList(
      grid::rasterGrob(img, width = grid::unit(1, "npc"),
                       height = grid::unit(1, "npc"), interpolate = TRUE),
      ...), vp = vp)
  }

  grobs <- list()
  for (i in seq_len(n)) {
    rw <- rows[[i]]

    # scene and fixations; markers as open circles 1.22 pt across, 0.35 pt lines
    points <- lapply(monkeys, function(mk) {
      f <- rw$monkeys[[mk]]$fixations
      grid::pointsGrob(f$x, f$y, pch = 1,
                       size = grid::unit(sqrt(1.5) / 0.75, "bigpts"),
                       default.units = "native",
                       gp = grid::gpar(col = fix_colors[[mk]], lwd = 0.35 * 96 / 72))
    })
    grobs <- c(grobs, list(do.call(panel, c(list(photo_raster(rw$photo, px_h, px_w),
                                                  1, i), points))))

    # the raw maps at native resolution, as Figure 1B shows them. The model
    # averages each within the 3 degree window; that step is not drawn.
    grobs <- c(grobs, list(panel(magma_raster(rw$meaning, px_h, px_w), 2, i),
                           panel(magma_raster(rw$salience, px_h, px_w), 3, i)))

    for (j in seq_along(monkeys)) {
      m <- rw$monkeys[[monkeys[j]]]
      label <- grid::textGrob(sprintf("r = %+.2f", m$r), x = 0.035, y = 0.955,
                              just = c("left", "top"),
                              gp = font(base_pt * 0.80, col = "white"))
      grobs <- c(grobs, list(panel(magma_raster(m$density, px_h, px_w), 2 + 2 * j, i),
                             panel(magma_raster(m$model, px_h, px_w), 3 + 2 * j, i,
                                   label)))
    }
  }

  # column titles over the first row, and one header per animal centered over
  # its pair of columns
  titles <- c("Scene and fixations", "Meaning map", "Salience map",
              rep(c("Fixation density", "Model prediction"), length(monkeys)))
  grobs <- c(grobs, lapply(seq_along(titles), function(k)
    grid::textGrob(titles[k], x = grid::unit(x_mid[k], "mm"),
                   y = grid::unit(y_top[1], "mm") + grid::unit(2.5, "bigpts"),
                   vjust = 0, gp = font(base_pt * 0.90))))
  grobs <- c(grobs, lapply(seq_along(monkeys), function(j)
    grid::textGrob(monkeys[j], x = grid::unit(mean(x_mid[c(2, 3) + 2 * j]), "mm"),
                   y = grid::unit(0.997 * height_mm, "mm"), vjust = 1,
                   gp = font(base_pt))))

  out <- grid::gTree(children = do.call(grid::gList, grobs))
  attr(out, "height_mm") <- height_mm
  out
}
