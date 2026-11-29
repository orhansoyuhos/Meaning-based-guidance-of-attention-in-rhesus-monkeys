# helper_fun/plotting/model_diagnostics_plots.R

#' Plot predicted fixation probability distributions by outcome
#'
#' Computes posterior expected predictions from a brms model (via `posterior_epred()`),
#' converts them to point predictions per observation, and plots mirrored density
#' distributions split by a binary outcome column (default `Fixated`).
#' Optionally adds a vertical threshold line and annotates/prints the percentage of
#' observations on each side of the threshold for each outcome.
#'
#' @param fit A fitted brms model used with `brms::posterior_epred()`.
#' @param df A data.frame containing the outcome column specified by `y_col` and
#'   any predictors needed by `fit`.
#' @param y_col Name of the binary outcome column in `df` (default "Fixated").
#' @param re_formula Random effects formula passed to `brms::posterior_epred()`
#'   (default NA for fixed effects only).
#' @param adjust Bandwidth adjustment passed to `geom_density()`.
#' @param cols Named vector of colors for outcome levels.
#' @param x_breaks Breaks for the x-axis.
#' @param show_mean_vline Logical; if TRUE, draws a dashed vertical line at `threshold`.
#' @param x_label X-axis label.
#' @param y_label Y-axis label.
#' @param threshold Numeric threshold for the vertical line and percentage splits.
#' @param annotate_pct Logical; if TRUE, annotates percentages on the plot.
#' @param print_pct Logical; if TRUE (and `annotate_pct` is TRUE), prints the percentage table.
#'
#' @return A ggplot object.
#'
#' @examples
#' \dontrun{
#' p <- plot_predprob_by_outcome(fit, df)
#' p
#' }
plot_predprob_by_outcome <- function(fit, df, y_col = "Fixated",
                                     re_formula = NA,
                                     adjust = 1.1,
                                     cols = c("Not fixated" = "#a9a9a9",
                                              "Fixated"     = "black"),
                                     x_breaks = seq(0, 1, by = 0.5),
                                     show_mean_vline = TRUE,
                                     x_label = "Predicted fixation probability",
                                     y_label = "Density",
                                     threshold = 0.5,
                                     annotate_pct = TRUE,
                                     print_pct = TRUE) {
  
  mu <- brms::posterior_epred(
    fit,
    newdata = df,
    re_formula = re_formula
  )
  p_hat <- colMeans(mu)
  
  df_dist <- tibble(
    p_hat = p_hat,
    Outcome = factor(df[[y_col]],
                     levels = c(0, 1),
                     labels = c("Not fixated", "Fixated"))
  ) %>%
    dplyr::filter(is.finite(p_hat), !is.na(Outcome))
  
  df_fix <- df_dist %>% dplyr::filter(Outcome == "Fixated")
  df_not <- df_dist %>% dplyr::filter(Outcome == "Not fixated")
  
  p <- ggplot() +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "gray80") +
    
    # Top: Fixated
    geom_density(
      data = df_fix,
      aes(x = p_hat, y = after_stat(density), color = Outcome, fill = Outcome),
      alpha = 0.70, linewidth = 0.40, adjust = adjust
    ) +
    
    # Bottom (mirrored): Not fixated
    geom_density(
      data = df_not,
      aes(x = p_hat, y = -after_stat(density), color = Outcome, fill = Outcome),
      alpha = 0.70, linewidth = 0.40, adjust = adjust
    ) +
    
    scale_x_continuous(
      limits = c(0, 1),
      breaks = x_breaks,
      expand = expansion(mult = c(0.01, 0.01))
    ) +
    scale_y_continuous(labels = function(x) abs(x)) +
    scale_color_manual(values = cols) +
    scale_fill_manual(values = cols) +
    labs(x = x_label, y = y_label) +
    theme_custom() +
    theme(
      legend.position      = c(0.02, 1),
      legend.justification = c("left", "top"),
      legend.key.width     = unit(0.21, "cm"),
      legend.key.height    = unit(0.21, "cm"),
      legend.key.spacing.y = unit(1.5, "pt"),
      legend.margin        = margin(0, 0, 0, 0),
      legend.text          = element_text(size = rel(0.93), margin = margin(l = 2))
    )

  # Vertical dashed line at threshold (default 0.5), from the axis up to the Fixated curve
  if (show_mean_vline) {
    d_fix <- stats::density(df_fix$p_hat, from = 0, to = 1, adjust = adjust)
    y_top <- stats::approx(d_fix$x, d_fix$y, xout = threshold)$y
    p <- p + annotate(
      "segment",
      x = threshold, xend = threshold, y = -Inf, yend = y_top,
      linetype = "dashed",
      linewidth = 0.40,
      colour = "black"
    )
  }
  
  if (annotate_pct) {
    pct_fmt <- function(x) sprintf("%.1f%%", 100 * x)
    
    # ties go to "Not fixated" side: <= threshold
    fix_le <- mean(df_fix$p_hat <= threshold, na.rm = TRUE)
    fix_gt <- mean(df_fix$p_hat >  threshold, na.rm = TRUE)
    not_le <- mean(df_not$p_hat <= threshold, na.rm = TRUE)
    not_gt <- mean(df_not$p_hat >  threshold, na.rm = TRUE)
    
    pct_tbl <- tibble::tibble(
      Outcome = c("Fixated", "Not fixated"),
      n = c(nrow(df_fix), nrow(df_not)),
      pct_leq = c(100 * fix_le, 100 * not_le),
      pct_gt  = c(100 * fix_gt, 100 * not_gt)
    )
    
    if (print_pct) {
      print(pct_tbl)
    }
    
    # % labels on each side of the threshold, near the midline (y = 0), on white
    # boxes so they read over the fill
    y_fix <- 0.4
    y_not <- -0.4
    x_left  <- threshold - 0.18
    x_right <- threshold + 0.18

    pct_label <- function(x, y, value) {
      annotate("label", x = x, y = y, label = pct_fmt(value),
               color = "black", size = 2.2, hjust = 0.5,
               fill = scales::alpha("white", 0.85), label.size = 0,
               label.padding = unit(0.06, "lines"), label.r = unit(0.05, "lines"))
    }

    p <- p +
      pct_label(x_left,  y_fix, fix_le) +
      pct_label(x_right, y_fix, fix_gt) +
      pct_label(x_left,  y_not, not_le) +
      pct_label(x_right, y_not, not_gt)
  }
  
  p
}
