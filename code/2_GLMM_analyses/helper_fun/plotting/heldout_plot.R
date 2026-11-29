# helper_fun/plotting/heldout_plot.R
#
# Figure S6: prediction of fixation selection on data the model has not seen.
#
# Four panels, a pair per animal and one tag for each pair. In the ROC panel the
# dashed gray curve is the model fitted and evaluated on all analyzed scenes of
# block 1, the fit the main text reports; the solid red curve is the five-fold
# cross-validated prediction, every location predicted by a model that never saw
# its scene, with a band giving the standard error across folds. The panel beside
# it gives that animal's held-out AUC fold by fold against the in-sample value,
# on a y axis shared by both animals. The curves are labeled in their own colors,
# with their AUC, in the lower right corner of the ROC panel.

#' Points of the ROC curve for one set of predictions
#'
#' @param p Predicted probability for each location.
#' @param fixated 1 for a fixated location, 0 otherwise.
#'
#' @return A data frame of false and true positive rates, starting at the origin.
roc_points <- function(p, fixated) {
  ord <- order(-p)
  y <- fixated[ord]
  data.frame(fpr = c(0, cumsum(y == 0) / sum(y == 0)),
             tpr = c(0, cumsum(y == 1) / sum(y == 1)))
}

#' Figure S6
#'
#' @param predictions One row per location and arm, from `run_heldout_prediction()`,
#'   stacked across subjects.
#' @param metrics One row per subject and arm, from the same call.
#' @param by_fold One row per subject and fold.
#' @param monkey_levels Panel order.
#' @param grid_n Points at which the per-fold ROC curves are interpolated for the
#'   standard-error band.
#'
#' @return A patchwork object.
plot_heldout_prediction <- function(predictions, metrics, by_fold,
                                    monkey_levels = c("Monkey V", "Monkey I"),
                                    grid_n = 201) {

  col_cv <- "#BF1200"     # held-out scenes, the meaning color used across the figures
  col_in <- "gray35"      # in sample
  grid <- seq(0, 1, length.out = grid_n)

  curve_of <- function(d) {
    r <- roc_points(d$p, d$Fixated)
    data.frame(fpr = grid, tpr = approx(r$fpr, r$tpr, xout = grid, ties = "ordered")$y)
  }

  roc_lines <- predictions %>%
    dplyr::filter(arm %in% c("In sample", "Held-out scenes")) %>%
    dplyr::group_by(Subject, arm) %>%
    dplyr::reframe(roc_points(p, Fixated))

  roc_band <- predictions %>%
    dplyr::filter(arm == "Held-out scenes") %>%
    dplyr::group_by(Subject, fold) %>%
    dplyr::reframe(curve_of(dplyr::pick(dplyr::everything()))) %>%
    dplyr::group_by(Subject, fpr) %>%
    dplyr::summarise(lower = mean(tpr) - sd(tpr) / sqrt(dplyr::n()),
                     upper = mean(tpr) + sd(tpr) / sqrt(dplyr::n()),
                     .groups = "drop")

  in_sample <- metrics %>% dplyr::filter(arm == "In sample")
  rng <- range(c(by_fold$auc, in_sample$auc))
  inset_limits <- c(rng[1] - 0.02, rng[2] + 0.02)

  # --- the per-fold AUC, beside its animal's ROC panel ---------------------
  fold_panel <- function(mk) {
    ggplot(dplyr::filter(by_fold, Subject == mk), aes(fold, auc)) +
      geom_hline(data = dplyr::filter(in_sample, Subject == mk),
                 aes(yintercept = auc), linetype = "dashed",
                 linewidth = 0.4, color = col_in) +
      geom_point(shape = 21, size = 1.3, stroke = 0.4,
                 fill = "white", color = col_cv) +
      annotate("text", x = 0.6, y = in_sample$auc[in_sample$Subject == mk],
               label = "in sample", hjust = 0, vjust = -0.6,
               size = 1.8, color = col_in) +
      scale_x_continuous(breaks = 1:max(by_fold$fold),
                         limits = c(0.4, max(by_fold$fold) + 0.6)) +
      scale_y_continuous(limits = inset_limits, breaks = seq(0.65, 0.80, by = 0.05)) +
      labs(x = "Cross-validation fold", y = "Held-out AUC") +
      theme_custom()
  }

  # --- ROC, with the curves labeled in the lower right corner ---------------
  roc_panel <- function(mk, show_y) {
    lines_mk <- roc_lines %>% dplyr::filter(Subject == mk)
    band_mk <- roc_band %>% dplyr::filter(Subject == mk)
    auc_mk <- metrics %>% dplyr::filter(Subject == mk)
    label_of <- function(a) sprintf("%s: %.3f", a, auc_mk$auc[auc_mk$arm == a])

    ggplot() +
      geom_abline(slope = 1, intercept = 0, linetype = "dotted",
                  linewidth = 0.25, color = "gray70") +
      geom_ribbon(data = band_mk, aes(x = fpr, ymin = lower, ymax = upper),
                  fill = col_cv, alpha = 0.3) +
      geom_line(data = dplyr::filter(lines_mk, arm == "Held-out scenes"),
                aes(fpr, tpr), color = col_cv, linewidth = 0.4) +
      geom_line(data = dplyr::filter(lines_mk, arm == "In sample"),
                aes(fpr, tpr), color = col_in, linewidth = 0.4, linetype = "dashed") +
      annotate("text", x = 0.97, y = 0.14, label = label_of("In sample"),
               hjust = 1, vjust = 0, size = 1.9, color = col_in) +
      annotate("text", x = 0.97, y = 0.04, label = label_of("Held-out scenes"),
               hjust = 1, vjust = 0, size = 1.9, color = col_cv) +
      coord_fixed(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
      scale_x_continuous(breaks = c(0, 0.5, 1), expand = expansion(mult = 0.02)) +
      scale_y_continuous(breaks = c(0, 0.5, 1), expand = expansion(mult = 0.02)) +
      labs(x = "False positive rate",
           y = if (show_y) "True positive rate" else NULL,
           title = mk) +
      theme_custom() +
      theme(plot.title = element_text(size = rel(1.0), hjust = 0.5, margin = margin(b = 4)),
            axis.text.y = if (show_y) element_text() else element_blank(),
            axis.ticks.y = if (show_y) element_line(color = "gray20", linewidth = 0.3)
                           else element_blank())
  }

  # Four panels, but one tag per animal: each tag labels that animal's pair,
  # the ROC curve and the folds behind it.
  pair <- function(mk, show_y) {
    (roc_panel(mk, show_y) | fold_panel(mk)) + plot_layout(widths = c(1, 0.85))
  }

  (wrap_elements(pair(monkey_levels[1], TRUE)) |
     wrap_elements(pair(monkey_levels[2], TRUE))) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(size = 9))
}
