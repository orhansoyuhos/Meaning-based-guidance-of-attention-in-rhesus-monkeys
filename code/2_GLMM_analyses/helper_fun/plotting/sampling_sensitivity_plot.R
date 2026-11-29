# helper_fun/plotting/sampling_sensitivity_plot.R

#' Figure S3: the Fixation model under three sampling scales
#'
#' Posterior estimates of the three spatial predictors at each scale, faceted by
#' animal, in the style of `create_coefficient_plot()` (Figure 2A and B):
#' firebrick zero line, horizontal 95% HDI bars and diamond points.
#'
#' @param stats Data frame from `get_sampling_sensitivity_stats()`, stacked
#'   across subjects.
#' @param monkey_levels Facet order.
#'
#' @return A ggplot object.
plot_sampling_sensitivity <- function(stats,
                                      monkey_levels = c("Monkey V", "Monkey I")) {

  deg <- "°"   # degree sign
  # theme_custom() blanks legend titles, so the labels name the scale directly.
  # The caption states that the exclusion distance equals the window diameter.
  rule_labels <- setNames(paste0(c("3", "2", "1"), deg, " window"),
                          c("3 deg", "2 deg", "1 deg"))
  # Purple rather than blue for the reduced scales: blue means salience in the
  # other figures.
  rule_colours <- setNames(c("gray20", "#6A51A3", "#BCBDDC"), rule_labels)
  term_labels <- c(meaning = "Meaning", salience = "Salience",
                   center_proximity = "Center proximity")

  d <- stats %>%
    mutate(
      monkey = factor(monkey, levels = monkey_levels),
      rule   = factor(rule_labels[rule], levels = rule_labels),
      label  = factor(term_labels[term],
                      levels = rev(c("Meaning", "Salience", "Center proximity")))
    )

  ggplot(d, aes(x = mean, y = label, colour = rule, fill = rule)) +
    geom_vline(xintercept = 0, color = "firebrick", linetype = "solid",
               linewidth = 0.5) +
    geom_errorbarh(aes(xmin = hdi_low, xmax = hdi_high), height = 0.3,
                   linewidth = 0.3, position = position_dodge(width = 0.55)) +
    geom_point(shape = 23, size = 1.5, position = position_dodge(width = 0.55)) +
    scale_colour_manual(values = rule_colours) +
    scale_fill_manual(values = rule_colours) +
    scale_x_continuous(breaks = c(0, 0.4, 0.8), limits = c(-0.05, 0.90)) +
    labs(x = expression(paste("Posterior estimate (", beta, ")")),
         y = NULL, colour = NULL, fill = NULL) +
    facet_wrap(~ monkey, nrow = 1) +
    theme_custom() +
    theme(
      legend.position = "bottom",
      panel.background = element_rect(fill = "white", color = NA),
      strip.background = element_rect(fill = "white", linewidth = 0.3),
      strip.text = element_text(face = "plain"),
      panel.spacing.x = unit(4, "mm"),
      axis.ticks.y = element_blank(),
      panel.grid.major.x = element_line(color = "gray90", linetype = "solid")
    )
}
