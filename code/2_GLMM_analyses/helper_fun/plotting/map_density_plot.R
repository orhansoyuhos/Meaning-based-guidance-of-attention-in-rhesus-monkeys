# helper_fun/plotting/map_density_plot.R
#
# Figure S4: whole-image correlations with the fixation density map of the first
# viewing, one point per scene, monkeys in rows. Drawn like Figure S11
# (plot_engagement_by_familiarity() in engagement_plots.R): violin, box and jittered
# scenes. Significance is marked with asterisks (*, p < 0.05; **, p < 0.01;
# ***, p < 0.001; ns, not significant):
#   - directly above a distribution: one-sample Wilcoxon signed-rank test against zero;
#   - above a bracket joining meaning and salience (panels B and C): paired Wilcoxon
#     signed-rank test of meaning against salience over scenes.
#
#   (A) Behavioral reference: the first viewing against the animal's second viewing
#       of the same scene.
#   (B) Correlation with each map.
#   (C) Correlation with the unique part of each map (semipartial correlation).
#
# Unlike Figure S11, the violins are trimmed at the data (correlations are bounded),
# the points are smaller and fainter so they do not hide the boxes, and the jitter
# has its own seed, so drawing the figure does not move the notebook's random-number
# stream.

#' Plot Figure S4
#'
#' @param map_corr Per-scene output of map_density_correlations() for both subjects,
#'   with a `Monkey` column ("Monkey V", "Monkey I").
#' @param repeat_corr Per-scene first-versus-repeat correlations (`r`) of the
#'   density-map chunk, with a `Monkey` column.
#' @param map_stats Output of summarise_map_density() for both subjects, with a
#'   `Monkey` column; supplies the test of each distribution against zero and the
#'   meaning-versus-salience test of panels B and C.
#'
#' @return A patchwork object.
plot_map_density <- function(map_corr, repeat_corr, map_stats) {
  fills   <- c("First vs. second viewing" = "gray60",
               Meaning = "#BF1200", Salience = "#0072BD")
  monkeys <- c("Monkey V", "Monkey I")
  ink     <- "gray20"
  star_size <- 4.5   # mm; asterisk glyphs are small, so larger than the 2.5 of the p labels in S11
  mark_size <- function(label) ifelse(label == "ns", 2.5, star_size)
  # Marks sit at fixed heights, the same in every panel and for both animals
  y_zero_ref <- 1.00   # test against zero, panel A, whose distribution reaches higher
  y_zero_map <- 0.78   # test against zero, panels B and C
  y_bracket  <- 1.00   # meaning against salience

  as_long <- function(d, cols) do.call(rbind, lapply(names(cols), function(lab)
    data.frame(Monkey = d$Monkey, x = lab, value = d[[cols[[lab]]]])))
  d_ref <- as_long(repeat_corr, c("First vs. second viewing" = "r"))
  d_map <- as_long(map_corr, c(Meaning = "r_meaning",  Salience = "r_salience"))
  d_sp  <- as_long(map_corr, c(Meaning = "sp_meaning", Salience = "sp_salience"))

  stars_of <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
                                 ifelse(p < 0.05, "*", "ns")))

  # test against zero: asterisks above each distribution
  zero_labels <- function(stat) {
    s <- map_stats[map_stats$statistic == stat, c("Monkey", "map", "p_vs_zero")]
    s$x <- if (stat == "first_vs_second_viewing") "First vs. second viewing"
           else c(meaning = "Meaning", salience = "Salience")[s$map]
    s$y <- if (stat == "first_vs_second_viewing") y_zero_ref else y_zero_map
    s$label <- stars_of(s$p_vs_zero)
    s
  }
  # meaning against salience: a bracket over both distributions, clear of their asterisks.
  # Letters sit on the bracket; asterisks ride high in their line, so they start lower.
  pair_labels <- function(stat) {
    s <- unique(map_stats[map_stats$statistic == stat, c("Monkey", "p_meaning_vs_salience")])
    s$y <- y_bracket
    s$label <- stars_of(s$p_meaning_vs_salience)
    s$label_y <- ifelse(s$label == "ns", y_bracket + 0.02, y_bracket - 0.01)
    s
  }
  z_ref <- zero_labels("first_vs_second_viewing")
  z_map <- zero_labels("correlation")
  z_sp  <- zero_labels("semipartial")
  b_map <- pair_labels("correlation")
  b_sp  <- pair_labels("semipartial")

  # one y axis for all three panels, so the panels can be read against each other,
  # with room at the top for the asterisks
  ylim <- c(floor(min(d_ref$value, d_map$value, d_sp$value) * 10) / 10, 1.1)

  panel <- function(d, zero, pair = NULL, show_y = FALSE, show_strip = FALSE) {
    lev <- intersect(names(fills), unique(d$x))
    d$Monkey    <- factor(d$Monkey, levels = monkeys)
    d$x         <- factor(d$x, levels = lev)
    zero$Monkey <- factor(zero$Monkey, levels = monkeys)
    zero$x      <- factor(zero$x, levels = lev)
    if (!is.null(pair)) pair$Monkey <- factor(pair$Monkey, levels = monkeys)
    bracket <- if (is.null(pair)) NULL else list(
      geom_segment(data = pair, aes(x = 1, xend = 2, y = y, yend = y),
                   inherit.aes = FALSE, linewidth = 0.3, colour = ink),
      geom_segment(data = pair, aes(x = 1, xend = 1, y = y, yend = y - 0.03),
                   inherit.aes = FALSE, linewidth = 0.3, colour = ink),
      geom_segment(data = pair, aes(x = 2, xend = 2, y = y, yend = y - 0.03),
                   inherit.aes = FALSE, linewidth = 0.3, colour = ink),
      geom_text(data = pair, aes(x = 1.5, y = label_y, label = label, size = I(mark_size(label))),
                inherit.aes = FALSE, vjust = 0, colour = ink))
    ggplot(d, aes(x = x, y = value, fill = x)) +
      geom_hline(yintercept = 0, colour = "gray60", linewidth = 0.3) +
      geom_violin(trim = TRUE, alpha = 0.3, color = NA) +
      geom_boxplot(width = 0.3, outlier.shape = NA, alpha = 0.6, color = "gray40") +
      geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1),
                 size = 0.5, alpha = 0.15, color = "gray40") +
      geom_text(data = zero, aes(x = x, y = y, label = label, size = I(mark_size(label))),
                inherit.aes = FALSE, vjust = 0, colour = ink) +
      bracket +
      facet_grid(Monkey ~ .) +
      scale_fill_manual(values = fills, guide = "none") +
      scale_x_discrete(labels = c("First vs. second viewing" = "First vs.\nsecond viewing")) +
      scale_y_continuous(limits = ylim, breaks = seq(-0.4, 1, 0.2)) +
      labs(x = NULL, y = if (show_y) "Correlation with fixation density" else NULL) +
      theme_custom() +
      theme(legend.position = "none",
            panel.background = element_rect(fill = "white", color = NA),
            strip.background = element_rect(fill = "white", linewidth = 0.3),
            strip.text = element_text(face = "plain"),
            strip.text.y = if (show_strip) element_text(face = "plain") else element_blank(),
            strip.background.y = if (show_strip) element_rect(fill = "white", linewidth = 0.3)
                                 else element_blank(),
            panel.spacing = unit(4, "mm"))
  }

  # No panel titles: the legend names the panels
  (panel(d_ref, z_ref, show_y = TRUE) |
     panel(d_map, z_map, pair = b_map) |
     panel(d_sp, z_sp, pair = b_sp, show_strip = TRUE)) +
    plot_layout(widths = c(1, 2, 2)) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(size = 9))
}
