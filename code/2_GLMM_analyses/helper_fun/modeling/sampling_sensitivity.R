# helper_fun/modeling/sampling_sensitivity.R
#
# Sensitivity of the Fixation model to the spatial scale of sampling.
#
# The main analysis uses one spatial scale in two places: predictor values are
# averaged over an approximately 3 degree window, and every non-fixated location
# lies at least 3 degrees from every fixation in its scene. With a 3 degree
# window each circle has a 1.5 degree radius, so a 3 degree separation is exactly
# the distance at which a non-fixated location's window stops overlapping any
# fixation's window.
#
# ../1_create_GLMM_data/sampling_sensitivity/create_GLMM_data_sensitivity.py
# rebuilds the modeling data at 2 and 1 degrees, applying the change to both.
# This file compares the coefficients and the Bayes R2 of the model refitted at
# each scale with those of the main fit.

#' Compare the Fixation model across sampling scales
#'
#' @param fit_published Fitted Fixation model at the main-analysis scale.
#' @param sensitivity List of arms, each a list with `label` (used in the `rule`
#'   column), `key` (file suffix, e.g. "2dva"), `fit` and `data`.
#' @param monkey_name Subject label.
#' @param published_label Label for the main-analysis scale.
#'
#' @return Invisibly, a data frame with one row per predictor and sampling scale:
#'   the posterior mean of the coefficient and its 95% HDI.
get_sampling_sensitivity_stats <- function(fit_published, sensitivity, monkey_name,
                                           published_label = "3 deg") {

  terms <- c(meaning = "Meaning", salience = "Salience",
             center_proximity = "CenterProximity")

  beta_rows <- function(fit, label) {
    do.call(rbind, lapply(names(terms), function(term) {
      v <- as_draws_df(fit)[[paste0("b_", term)]]
      h <- bayestestR::hdi(v, ci = 0.95)
      data.frame(monkey = monkey_name, rule = label, term = term, mean = mean(v),
                 hdi_low = h$CI_low, hdi_high = h$CI_high)
    }))
  }

  r2 <- c(setNames(brms::bayes_R2(fit_published, re_formula = NA)[1, "Estimate"],
                   published_label),
          sapply(sensitivity, function(a)
            brms::bayes_R2(a$fit, re_formula = NA)[1, "Estimate"]))
  names(r2) <- c(published_label, vapply(sensitivity, `[[`, "", "label"))

  out <- rbind(beta_rows(fit_published, published_label),
               do.call(rbind, lapply(sensitivity,
                                     function(a) beta_rows(a$fit, a$label))))

  scales <- names(r2)

  cat(sprintf("--- %s: Fixation model across sampling scales ---\n", monkey_name))
  cat("  model Bayes R2:  ")
  cat(paste(sprintf("%s = %.3f", scales, r2), collapse = "   "), "\n")

  for (tm in names(terms)) {
    b <- out[out$term == tm, ]
    vals <- vapply(scales, function(k) {
      i <- which(b$rule == k)
      sprintf("%s = %+.3f [%+.3f, %+.3f]", k, b$mean[i], b$hdi_low[i], b$hdi_high[i])
    }, "")
    cat(sprintf("  %s\n", tm))
    cat("    beta   ", paste(vals, collapse = "   "), "\n")
  }

  invisible(out)
}
