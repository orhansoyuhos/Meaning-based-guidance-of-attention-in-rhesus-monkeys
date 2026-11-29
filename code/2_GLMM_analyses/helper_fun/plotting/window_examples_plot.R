# helper_fun/plotting/window_examples_plot.R
#
# Figure 3C: example 3 degree windows by local meaning and salience.
#
# Each animal's sampled locations fall into nine groups: meaning in the bottom, middle or top
# third of the animal's sampled locations, by salience in the same thirds. Within a group,
# locations are ranked by their distance, in z units, from the group's median meaning and
# salience, keeping the most typical location of each scene; only windows that lie wholly inside
# the image take part. The examples, listed in the Figure 3 chunk, come from the 25 most
# typical scenes of their group, each scene once. Each is drawn as the circle over which the
# model averages meaning and salience, cut from the scene image, and labeled with the fixation
# probability its animal's Fixation model predicts at the window's meaning and salience.


#' Rank an animal's sampled locations by how typical they are of their group
#'
#' @param df An animal's GLMM data: z-scored `meaning` and `salience`, and `x`, `y` in image
#'   pixels (origin top left).
#' @param radius Window radius in pixels. Stage 1 averages the maps over define_mask(115), a
#'   disk of radius 57 px.
#' @param image_size Image height and width in pixels.
#'
#' @return One row per group and scene, the scene's most typical location, with `group`
#'   ("<meaning third> <salience third>", each "Low", "Middle" or "High") and its `rank`
#'   within the group.
rank_typical_windows <- function(df, radius = 57, image_size = c(1080, 1440)) {
  thirds <- c("Low", "Middle", "High")
  q_m <- quantile(df$meaning, c(1, 2) / 3)
  q_s <- quantile(df$salience, c(1, 2) / 3)
  df %>%
    mutate(m_level = cut(meaning, c(-Inf, q_m, Inf), labels = thirds),
           s_level = cut(salience, c(-Inf, q_s, Inf), labels = thirds)) %>%
    filter(x >= radius, x <= image_size[2] - 1 - radius,
           y >= radius, y <= image_size[1] - 1 - radius) %>%
    mutate(group = paste(m_level, s_level)) %>%
    group_by(group) %>%
    mutate(dist = sqrt((meaning - median(meaning))^2 + (salience - median(salience))^2)) %>%
    group_by(group, Scene) %>%
    slice_min(dist, n = 1, with_ties = FALSE) %>%
    group_by(group) %>%
    arrange(dist, .by_group = TRUE) %>%
    mutate(rank = row_number()) %>%
    ungroup()
}


#' Fixation probability the Fixation model predicts at given meaning and salience
#'
#' As in plot_GLMM_interaction(): every other numeric predictor at 0 (its average) and the
#' group-level effects left out.
#'
#' @return The posterior mean probability for each meaning-salience pair.
predict_fixation <- function(fit, df, meaning, salience) {
  nd <- df[rep(1, length(meaning)), ]
  num <- names(nd)[sapply(nd, is.numeric) & !names(nd) %in% c("Fixated", "Scene")]
  nd[num] <- 0
  nd$meaning <- meaning
  nd$salience <- salience
  colMeans(posterior_epred(fit, newdata = nd, re_formula = NA))
}


#' Look up the Figure 3C examples, check them against the selection rule, and predict
#'
#' @param dfs,fits Named lists of the animals' GLMM data and Fixation models.
#' @param picks A data frame with `group`, `monkey` and `Scene`.
#' @param n_short The examples must come from this many most typical scenes of their group.
#'
#' @return The picks with their location, z-scored meaning and salience, `rank`, outcome
#'   (`Fixated`) and predicted fixation probability (`p_fix`).
select_window_examples <- function(dfs, fits, picks, n_short = 25) {
  ranked <- bind_rows(lapply(names(dfs), function(mk)
    mutate(rank_typical_windows(dfs[[mk]]), monkey = mk)))
  ex <- picks %>% left_join(ranked, by = c("group", "monkey", "Scene"))
  bad <- ex %>% filter(is.na(rank) | rank > n_short)
  if (nrow(bad) > 0 || anyDuplicated(ex$Scene)) {
    stop("Figure 3C examples must come from the ", n_short, " most typical scenes of their ",
         "group, each scene once. Not met by: ",
         paste(bad$monkey, bad$group, bad$Scene, collapse = "; "))
  }
  ex %>%
    group_by(monkey) %>%
    mutate(p_fix = predict_fixation(fits[[first(monkey)]], dfs[[first(monkey)]],
                                    meaning, salience)) %>%
    ungroup()
}


#' The window around a location, as a raster that is transparent outside the circle
window_raster <- function(scene_dir, scene, x, y, radius = 57) {
  disk <- outer(-radius:radius, -radius:radius, function(i, j) i^2 + j^2 <= radius^2)
  a <- read_scene_image(scene_dir, scene)[(y + 1 - radius):(y + 1 + radius),
                                          (x + 1 - radius):(x + 1 + radius), , drop = FALSE]
  as.raster(matrix(grDevices::rgb(a[, , 1], a[, , 2], a[, , 3], alpha = ifelse(disk, 255, 0),
                                  maxColorValue = 255),
                   nrow = 2 * radius + 1))
}


#' Figure 3C
#'
#' Rows are meaning and columns salience, each low, average and high. In each group the two
#' examples of the first animal sit on the left and those of the second on the right, the more
#' typical above. Each circle is outlined in the color of its salience third and labeled with
#' its predicted fixation probability.
#'
#' @param ex Output of select_window_examples().
#' @param scene_dir Folder of the scene images.
#' @param colors Outline colors for low, average and high salience.
#' @param monkeys The animals, left to right within each group.
#'
#' @return A ggplot object with a fixed aspect ratio.
plot_window_examples <- function(ex, scene_dir, colors, monkeys = c("Monkey V", "Monkey I")) {
  thirds <- c("Low", "Middle", "High")
  shown  <- c("Low", "Average", "High")       # as in panels A and B
  gap_in <- 0.08; gap_ex <- 0.03; gap_col <- 0.2; gap_row <- 0.18; ex_h <- 1.36
  cell_w <- 2 + gap_in; cell_h <- 2 * ex_h + gap_ex
  top <- 3 * cell_h + 2 * gap_row; grid_w <- 3 * cell_w + 2 * gap_col

  d <- ex %>%
    mutate(m_level = word(group, 1), s_level = factor(word(group, 2), thirds)) %>%
    group_by(group, monkey) %>%
    mutate(j = rank(rank)) %>%
    ungroup() %>%
    mutate(k  = match(monkey, monkeys),
           cx = (as.integer(s_level) - 1) * (cell_w + gap_col) + (k - 1) * (1 + gap_in) + 0.5,
           cy = (match(m_level, thirds) - 1) * (cell_h + gap_row) + cell_h - 0.5 -
                (j - 1) * (ex_h + gap_ex))

  p <- ggplot() +
    coord_fixed(xlim = c(-0.85, grid_w + 0.02), ylim = c(0, top + 0.8), expand = FALSE, clip = "off")
  for (i in seq_len(nrow(d))) {
    p <- p + annotation_raster(window_raster(scene_dir, d$Scene[i], d$x[i], d$y[i]),
                               interpolate = TRUE,
                               xmin = d$cx[i] - 0.5, xmax = d$cx[i] + 0.5,
                               ymin = d$cy[i] - 0.5, ymax = d$cy[i] + 0.5)
  }
  heads <- tibble(x = (0:2) * (cell_w + gap_col) + cell_w / 2, y = top + 0.2, label = shown)
  rows  <- tibble(y = (0:2) * (cell_h + gap_row) + cell_h / 2, label = shown)

  p +
    ggforce::geom_circle(data = d, aes(x0 = cx, y0 = cy, r = 0.5, colour = s_level),
                         linewidth = 0.4, inherit.aes = FALSE) +
    geom_text(data = d, aes(cx, cy - 0.67, label = sprintf("%.2f", p_fix)),
              size = 5 / .pt, colour = "gray20") +
    geom_text(data = heads, aes(x, y, label = label), size = 6 / .pt, colour = "gray20") +
    annotate("text", x = grid_w / 2, y = top + 0.6, label = "Salience",
             size = 7 / .pt, colour = "gray20") +
    geom_text(data = rows, aes(-0.28, y, label = label), angle = 90,
              size = 6 / .pt, colour = "gray20") +
    annotate("text", x = -0.68, y = top / 2, label = "Meaning", angle = 90,
             size = 7 / .pt, colour = "gray20") +
    scale_colour_manual(values = setNames(colors, thirds), guide = "none") +
    theme_void(base_size = 7)
}
