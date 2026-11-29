# helper_fun/modeling/model_fit_metrics.R

#' Bayes R2 with HDI (fixed effects only by default)
#'
#' Computes posterior draws of Bayes R2 from a brms model (optionally on `newdata`)
#' and summarizes them with mean, SD, and an HDI interval.
#'
#' @param fit A fitted brms model (`brmsfit`).
#' @param ci Credible interval width for the HDI (default 0.95).
#' @param newdata Optional data.frame for computing Bayes R2 on new data.
#' @param re_formula brms random effects formula. Default `NA` computes fixed effects only.
#'
#' @return A tibble with columns `R2_mean`, `R2_sd`, `HDI_lower`, `HDI_upper`.
#'
#' @examples
#' \dontrun{
#' bayes_r2_hdi(fit)
#' }
bayes_r2_hdi <- function(fit, ci = 0.95, newdata = NULL, re_formula = NA) {
  r2_draws <- brms::bayes_R2(
    fit,
    newdata    = newdata, 
    summary    = FALSE,
    re_formula = re_formula
  )
  
  hdi_r2 <- bayestestR::hdi(r2_draws, ci = ci)
  
  tibble(
    R2_mean   = mean(r2_draws),
    R2_sd     = sd(r2_draws),
    HDI_lower = hdi_r2$CI_low,
    HDI_upper = hdi_r2$CI_high
  )
}

#' Posterior correlation cor(y, E[y|x]) with HDI
#'
#' Computes posterior expected predictions on the response scale via
#' `brms::posterior_epred()`, then, for each posterior draw, the correlation
#' between observed `y` and that draw's expected predictions. Summarizes the
#' resulting correlation draws with mean, SD, and an HDI.
#'
#' @param fit A fitted brms model (`brmsfit`).
#' @param newdata Optional data.frame used for predictions and for extracting observed y.
#'   Defaults to `fit$data`.
#' @param y Optional. If NULL, tries to infer the response column name from the model
#'   formula and pulls it from `newdata`. If a character string, uses that column name
#'   from `newdata`. Otherwise, treats `y` as a numeric vector of observed responses.
#' @param ci Credible interval width for the HDI (default 0.95).
#' @param re_formula brms random effects formula. Default `NA` computes fixed effects only.
#'
#' @return A tibble with columns `r_mean`, `r_sd`, `HDI_lower`, `HDI_upper`.
#'
#' @examples
#' \dontrun{
#' bayes_cor_hdi(fit)
#' bayes_cor_hdi(fit, y = "Fixated")
#' }
bayes_cor_hdi <- function(fit, newdata = NULL, y = NULL, ci = 0.95, re_formula = NA) {
  if (is.null(newdata)) newdata <- fit$data
  
  # --- observed y ---
  y_obs <- if (is.null(y)) {
    resp <- as.character(fit$formula$formula)[2]
    if (!resp %in% names(newdata)) {
      stop("Couldn't infer the response column name. Please pass y = 'response_column'.")
    }
    newdata[[resp]]
  } else if (is.character(y)) {
    newdata[[y]]
  } else {
    y
  }
  
  # --- posterior expected predictions on response scale ---
  mu <- brms::posterior_epred(fit, newdata = newdata, re_formula = re_formula)
  
  # --- correlation per posterior draw ---
  r_draws <- apply(mu, 1, function(m) cor(y_obs, m, use = "complete.obs"))
  
  hdi_r <- bayestestR::hdi(r_draws, ci = ci)
  
  tibble(
    r_mean    = mean(r_draws),
    r_sd      = sd(r_draws),
    HDI_lower = hdi_r$CI_low,
    HDI_upper = hdi_r$CI_high
  )
}
