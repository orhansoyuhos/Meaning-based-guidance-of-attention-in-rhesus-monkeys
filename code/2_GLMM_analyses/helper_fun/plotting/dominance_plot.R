# helper_fun/plotting/dominance_plot.R
#
# Figure S8: contribution of each spatial predictor across model subsets.
#
# Each bar is one predictor's increment in Bayesian R2 (absolute delta R2) in one
# model. Blocks give the predictor and rows the model; the bottom row of each
# block is the full model, whose value is the unique contribution that Figure
# 2G-H shows as a percentage. Models are named in the order meaning, salience,
# center proximity, so the same model has the same label in every block.
#
# No legend: the strips and row labels name everything, and each predictor keeps
# its Figure 2G-H color.

#' Plot the dominance decomposition of the Fixation model
#'
#' @param increments The `increments` data frame from `get_dominance_stats()`,
#'   for both animals.
#'
#' @return A ggplot object.
plot_dominance <- function(increments) {

  pred_colours <- c(Meaning = "#BF1200", Salience = "#0072BD", Center = "#006600")
  pred_levels  <- names(pred_colours)

  # The row is labeled with the model the predictor contributes to, not with
  # the subset it was added to, so that one label means one model everywhere.
  model_label <- function(predictor, given, subset_size) {
    ifelse(
      subset_size == 0, paste(predictor, "only"),
      ifelse(
        subset_size == 2, "Full model",
        vapply(seq_along(predictor), function(i) {
          members <- c(as.character(predictor[i]), given[i])
          paste(pred_levels[sort(match(members, pred_levels))], collapse = " + ")
        }, "")
      )
    )
  }

  model_order <- c("Meaning only", "Salience only", "Center only",
                   "Meaning + Salience", "Meaning + Center", "Salience + Center",
                   "Full model")

  d <- increments %>%
    mutate(
      monkey    = factor(monkey, levels = c("Monkey V", "Monkey I")),
      predictor = factor(predictor, levels = pred_levels),
      # Broken over two lines: rotated on the left edge, one line does not fit
      # the height of a four-bar panel and gets clipped.
      strip     = factor(paste0("Contribution\nof ", tolower(predictor)),
                         levels = paste0("Contribution\nof ", tolower(pred_levels))),
      model     = factor(model_label(predictor, given, subset_size),
                         levels = rev(model_order))
    )

  ggplot(d, aes(x = mean, y = model, fill = predictor)) +
    geom_vline(xintercept = 0, color = "firebrick", linetype = "solid",
               linewidth = 0.5) +
    geom_col(width = 0.62) +
    geom_errorbarh(aes(xmin = hdi_low, xmax = hdi_high), height = 0.22,
                   colour = "gray20", linewidth = 0.4) +
    facet_grid(strip ~ monkey, scales = "free_y", space = "free_y",
               switch = "y") +
    scale_fill_manual(values = pred_colours, guide = "none") +
    scale_x_continuous(breaks = c(0, 0.1, 0.2)) +
    labs(x = expression(paste("Variance explained (", Delta, R^2, ")")),
         y = NULL) +   # rows are model names; a "Model" title only adds clutter
    theme_custom() +
    theme(
      axis.ticks.y = element_blank(),
      panel.grid.major.x = element_line(color = "gray90", linetype = "solid"),
      panel.background = element_rect(fill = "white", color = NA),
      strip.background = element_rect(fill = "white", linewidth = 0.3),
      strip.background.y = element_rect(fill = "white", linewidth = 0.3),
      strip.text = element_text(face = "plain"),
      strip.placement = "outside",
      strip.text.y.left = element_text(angle = 90, lineheight = 0.9),
      panel.spacing.x = unit(4, "mm"),
      panel.spacing.y = unit(2, "mm")
    )
}
