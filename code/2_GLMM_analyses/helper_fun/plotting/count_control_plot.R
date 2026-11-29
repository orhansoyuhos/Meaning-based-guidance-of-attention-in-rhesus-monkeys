# helper_fun/plotting/count_control_plot.R

#' Figure S12: engagement effects in the first 10 fixations of each trial
#'
#' Follows the styling of `create_coefficient_plot()` used for Figure 5C-D:
#' firebrick zero line, horizontal error bars, diamond points, and a light
#' vertical grid. The two models are distinguished by fill color, with the
#' full Engagement model in the same gray used in Figure 5.
#'
#' @param stats Data frame from `get_count_control_stats()`, stacked across
#'   subjects, with columns monkey, model, term, mean, hdi_low, hdi_high.
#' @param monkey_levels Facet order.
#' @param x_breaks,x_limits Passed to `scale_x_continuous()`.
#' @param model_colours Named colors for the two models.
#'
#' @return A ggplot object.
plot_count_control <- function(stats,
                               monkey_levels = c("Monkey V", "Monkey I"),
                               x_breaks = c(-0.3, 0, 0.3),
                               x_limits = c(-0.35, 0.45),
                               model_colours = c(`Full model`        = "gray20",
                                                 `First 10 fixations` = "#0072BD")) {

  # Same label transform as create_coefficient_plot(), so the terms read
  # identically to Figure 5C-D.
  d <- stats %>%
    mutate(
      monkey = factor(monkey, levels = monkey_levels),
      model  = factor(model, levels = names(model_colours)),
      label  = str_replace_all(term, "_", " ") %>%
               str_replace_all(":", " x ") %>%
               tools::toTitleCase(),
      term_ordered = factor(label, levels = rev(unique(label)))
    )

  ggplot(d, aes(x = mean, y = term_ordered, colour = model, fill = model)) +
    geom_vline(xintercept = 0, color = "firebrick", linetype = "solid",
               linewidth = 0.5) +
    geom_errorbarh(aes(xmin = hdi_low, xmax = hdi_high), height = 0.3,
                   linewidth = 0.3, position = position_dodge(width = 0.55)) +
    geom_point(shape = 23, size = 1.5,
               position = position_dodge(width = 0.55)) +
    facet_wrap(~ monkey, nrow = 1) +
    scale_colour_manual(values = model_colours) +
    scale_fill_manual(values = model_colours) +
    scale_x_continuous(breaks = x_breaks, limits = x_limits) +
    labs(x = expression(paste("Posterior estimate (", beta, ")")),
         y = NULL, colour = NULL, fill = NULL) +
    theme_custom() +
    theme(
      legend.position = "bottom",
      axis.ticks.y = element_blank(),
      panel.grid.major.x = element_line(color = "gray90", linetype = "solid"),
      panel.background = element_rect(fill = "white", color = NA),
      strip.background = element_rect(fill = "white", linewidth = 0.3),
      strip.text = element_text(face = "plain"),
      panel.spacing.x = unit(4, "mm")
    )
}
