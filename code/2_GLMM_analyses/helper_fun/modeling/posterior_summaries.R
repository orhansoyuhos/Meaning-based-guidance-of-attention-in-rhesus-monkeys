# helper_fun/modeling/posterior_summaries.R

#' Summarize posterior predictions
#'
#' Computes mean predicted probability and 95% interval bounds (2.5% and 97.5%
#' quantiles) across posterior draws for each column in `pred_matrix`, returning
#' a tibble aligned with `x_values`.
#'
#' @param pred_matrix A matrix of posterior predictions where columns correspond
#'   to `x_values` and rows correspond to posterior draws.
#' @param x_values A vector of x-values corresponding to the columns of `pred_matrix`.
#'
#' @return A tibble with columns: `value`, `prob`, `lower`, `upper`.
#'
#' @examples
#' \dontrun{
#' s <- summarize_preds(dpred, grid$meaning)
#' }
summarize_preds <- function(pred_matrix, x_values) {
  tibble(
    value = x_values,
    prob  = colMeans(pred_matrix),
    lower = apply(pred_matrix, 2, quantile, probs = 0.025),
    upper = apply(pred_matrix, 2, quantile, probs = 0.975)
  )
}


#' Print the fixation probabilities the Results quote from Figure 2C and D
#'
#' The predicted probability of fixation at a location with average features, and
#' one SD above average on meaning or on salience. As in the Figure 2 curves
#' (`create_marginal_effects_faceted()`), the prediction uses the fixed effects only,
#' holds the other predictors at 0 (their mean), and is the posterior mean.
#'
#' @param fit A fitted brms Fixation model.
#' @param monkey_name Character label printed in the header.
#'
#' @return Invisibly, the three probabilities.
print_fixation_probabilities <- function(fit, monkey_name) {
  grid <- tibble(meaning          = c(0, 1, 0),
                 salience         = c(0, 0, 1),
                 center_proximity = 0,
                 Familiarity      = 0)
  p <- colMeans(posterior_epred(fit, newdata = grid, re_formula = NA))
  cat(sprintf("--- %s: predicted fixation probability ---\n", monkey_name))
  cat(sprintf("  average location %.1f%%   +1 SD meaning %.1f%%   +1 SD salience %.1f%%\n",
              100 * p[1], 100 * p[2], 100 * p[3]))
  invisible(p)
}
