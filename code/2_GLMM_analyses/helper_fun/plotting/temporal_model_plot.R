# helper_fun/plotting/temporal_model_plot.R
#
# Figure S5: the Temporal model. Posterior estimates of each spatial predictor for
# fixations 1-3, 4-6, 7-10 and 11+ of the trial, animals in columns. Diamonds and
# 95% HDI bars as in the coefficient plots; predictor colors as in Figure 2 and
# Figure S8.

#' Plot Figure S5
#'
#' @param stats Output of get_temporal_model_stats() for both subjects, stacked.
#' @param monkey_levels Facet order.
#'
#' @return A ggplot object.
plot_temporal_model <- function(stats, monkey_levels = c("Monkey V", "Monkey I")) {

  pred_colours <- c(Meaning = "#BF1200", Salience = "#0072BD",
                    `Center proximity` = "#006600")
  term_labels  <- c(meaning = "Meaning", salience = "Salience",
                    center_proximity = "Center proximity")
  groups       <- c("1-3", "4-6", "7-10", "11+")
  group_labels <- c("1–3", "4–6", "7–10", "11+")   # en dashes

  d <- stats %>%
    filter(measure == "beta", term %in% names(term_labels)) %>%
    mutate(monkey    = factor(monkey, levels = monkey_levels),
           fixations = factor(fixations, levels = groups, labels = group_labels),
           label     = factor(term_labels[term], levels = term_labels))

  dodge <- position_dodge(width = 0.45)

  ggplot(d, aes(x = fixations, y = mean, colour = label, fill = label, group = label)) +
    geom_hline(yintercept = 0, colour = "gray60", linewidth = 0.3) +
    geom_line(position = dodge, linewidth = 0.35, alpha = 0.6) +
    geom_errorbar(aes(ymin = hdi_low, ymax = hdi_high), width = 0,
                  linewidth = 0.4, position = dodge) +
    geom_point(shape = 23, size = 1.5, position = dodge) +
    facet_wrap(~ monkey, nrow = 1) +
    scale_colour_manual(values = pred_colours) +
    scale_fill_manual(values = pred_colours) +
    labs(x = "Fixation order", y = expression(paste("Posterior estimate (", beta, ")")),
         colour = NULL, fill = NULL) +
    theme_custom() +
    theme(legend.position = "bottom",
          panel.background = element_rect(fill = "white", color = NA),
          strip.background = element_rect(fill = "white", linewidth = 0.3),
          strip.text = element_text(face = "plain"),
          panel.spacing.x = unit(4, "mm"))
}
