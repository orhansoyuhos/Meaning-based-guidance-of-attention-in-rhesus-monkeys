# helper_fun/modeling/map_density_correlation.R
#
# Figure S4: fixation density over the whole image. For each scene the
# meaning and salience maps are correlated with the observed fixation density map of
# the first viewing. No non-fixated locations are sampled and no model is fitted, as in
# Henderson and Hayes (2017), who related meaning and salience maps to human attention maps.
#
# Two statistics per map:
#   correlation   Pearson r between the map and the fixation density map.
#   semipartial   r between the density map and the unique part of the map: its
#                 residual after regressing it on the other map and on center
#                 proximity, i.e. what it shares with neither.
#
# Everything is on the grid of the repeat-viewing reference and the model-map chunk:
# 40 px bins, density maps from make_density_map() (3 deg FWHM, border-corrected), and
# predictors from predictor_grids_3deg.csv (the 3 deg window mean, averaged within each
# bin), so the three comparisons of fixation density share one scale.

#' Per-scene correlations between each map and the fixation density map
#'
#' @param glmm_data A subject's block-1 GLMM data. `density_fun` decides which rows
#'   enter the density map (the notebook's make_density_map() keeps the fixations).
#' @param predictor_grids The table read from predictor_grids_3deg.csv.
#' @param density_fun Function of one scene's rows that returns its fixation density
#'   map as a matrix on the grid of `predictor_grids`.
#'
#' @return One row per scene: the correlation (`r_`) and the semipartial correlation
#'   (`sp_`) of the density map with the meaning and the salience map.
map_density_correlations <- function(glmm_data, predictor_grids, density_fun) {
  scenes <- sort(unique(glmm_data$Scene))
  do.call(rbind, lapply(scenes, function(sc) {
    dens <- density_fun(glmm_data[glmm_data$Scene == sc, ])
    g <- predictor_grids[predictor_grids$scene == sc, ]
    stopifnot(nrow(g) == length(dens))
    as_map <- function(v) {
      m <- matrix(NA_real_, nrow(dens), ncol(dens))
      m[cbind(g$row, g$col)] <- g[[v]]
      stopifnot(!anyNA(m))
      as.vector(m)
    }
    y  <- as.vector(dens)
    me <- as_map("meaning"); sa <- as_map("salience"); cp <- as_map("center_proximity")
    unique_part <- function(x, a, b) stats::resid(stats::lm(x ~ a + b))
    data.frame(Scene       = sc,
               r_meaning   = stats::cor(y, me),
               r_salience  = stats::cor(y, sa),
               sp_meaning  = stats::cor(y, unique_part(me, sa, cp)),
               sp_salience = stats::cor(y, unique_part(sa, me, cp)))
  }))
}


#' Summary of the per-scene correlations for one subject
#'
#' For every distribution in Figure S4: the mean across scenes with a 95% percentile
#' bootstrap interval (scenes resampled), and a one-sample Wilcoxon signed-rank test
#' against zero (`p_vs_zero`). For the map correlations, also a paired Wilcoxon
#' signed-rank test of meaning against salience,
#' paired by scene (`p_meaning_vs_salience`). The bootstrap runs under its own seed
#' (withr::with_seed), so the chunk leaves the notebook's random-number stream, and
#' with it every later figure, unchanged.
#'
#' @param per_scene Output of map_density_correlations() for one subject.
#' @param repeat_r Optional per-scene first-versus-repeat correlations (panel A),
#'   summarized in a final row. It comes after the map rows, so their bootstrap draws
#'   do not depend on it.
#' @param n_boot Number of bootstrap resamples.
#' @param seed Seed for the bootstrap.
#'
#' @return One row per distribution; `p_meaning_vs_salience` is repeated on both rows
#'   of a pair and is NA for the repeat-viewing row.
summarise_map_density <- function(per_scene, repeat_r = NULL, n_boot = 10000, seed = 1) {
  boot_ci <- function(x) {
    idx <- matrix(sample.int(length(x), length(x) * n_boot, replace = TRUE), nrow = n_boot)
    stats::quantile(rowMeans(matrix(x[idx], nrow = n_boot)), c(0.025, 0.975), names = FALSE)
  }
  one_row <- function(stat, map, x, p_pair) {
    ci <- boot_ci(x)
    data.frame(statistic = stat, map = map, mean = mean(x),
               ci_low = ci[1], ci_high = ci[2],
               n_scenes = length(x), p_meaning_vs_salience = p_pair,
               p_vs_zero = stats::wilcox.test(x, mu = 0)$p.value)
  }
  columns <- list(correlation = c(meaning = "r_meaning",  salience = "r_salience"),
                  semipartial = c(meaning = "sp_meaning", salience = "sp_salience"))
  withr::with_seed(seed, {
    rows <- do.call(rbind, lapply(names(columns), function(stat) {
      cols <- columns[[stat]]
      p <- stats::wilcox.test(per_scene[[cols[["meaning"]]]], per_scene[[cols[["salience"]]]],
                              paired = TRUE)$p.value
      do.call(rbind, lapply(names(cols), function(map)
        one_row(stat, map, per_scene[[cols[[map]]]], p)))
    }))
    if (!is.null(repeat_r))
      rows <- rbind(rows, one_row("first_vs_second_viewing", NA_character_, repeat_r, NA_real_))
    rows
  })
}
