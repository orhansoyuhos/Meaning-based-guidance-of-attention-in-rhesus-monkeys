# helper_fun/plotting/r2_decomposition.R

#' Plot percentage decomposition of explained variance (R2 share) by predictor
#'
#' Creates a bar chart of predictor contributions to explained variance using a
#' data frame containing percentage values. If the maximum `pct` is small (<= 1.5),
#' the function assumes proportions and multiplies by 100. Bars are colored by
#' predictor, with error bars from `pct_lower` to `pct_upper`.
#'
#' @param pct_df A data.frame with at least columns `Predictor`, `pct`,
#'   `pct_lower` and `pct_upper`.
#' @param pred_colors Named vector of fill colors for predictors.
#' @param y_limits Optional y-axis limits, as `c(ymin, ymax)`.
#' @param y_breaks Optional y-axis breaks; if `NULL`, `scales::pretty_breaks(n = 6)`.
#'
#' @return A ggplot object.
#'
#' @examples
#' \dontrun{
#' p <- plot_r2_decomp_pct(pct_df)
#' p
#' }
plot_r2_decomp_pct <- function(pct_df,
                               pred_colors = c(
                                 Meaning = "#BF1200",
                                 Salience = "#0072BD",
                                 CenterProximity = "#006600"
                               ),
                               y_limits = NULL,
                               y_breaks = NULL) {
  
  if (max(pct_df$pct, na.rm = TRUE) <= 1.5) {
    pct_df <- pct_df %>% mutate(
      pct       = 100 * pct,
      pct_lower = 100 * pct_lower,
      pct_upper = 100 * pct_upper
    )
  }
  
  pct_df %>%
    mutate(
      Predictor = factor(Predictor, levels = c("Meaning", "Salience", "CenterProximity"))
    ) %>%
    ggplot(aes(x = Predictor, y = pct, fill = Predictor)) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.3) +
    geom_col(
      width     = 0.68,
      linewidth = 0.5
    ) +
    geom_errorbar(
      aes(ymin = pct_lower, ymax = pct_upper),
      width     = 0.2,
      color     = "gray20",
      linewidth = 0.3
    ) +
    scale_x_discrete(labels = c(
      Meaning = "Meaning",
      Salience = "Salience",
      CenterProximity = "Center\nProximity"
    )) +
    scale_fill_manual(
      values = pred_colors,
      breaks = c("Meaning", "Salience", "CenterProximity"),
      labels = c("Meaning", "Salience", "Center proximity")
    ) +
    scale_y_continuous(
      limits = y_limits,
      breaks = if (is.null(y_breaks)) scales::pretty_breaks(n = 6) else y_breaks,
      expand = expansion(mult = c(0.05, 0.20)) 
    ) +
    labs(
      x = NULL,
      y = "Share of explained variance (%)",
      fill = NULL
    ) +
    theme_custom() +
    theme(
      legend.position  = "none",
      axis.text.x      = element_text(size = rel(0.93), angle = 0, vjust = 1, lineheight = 0.9)
    )
}
