# helper_fun/modeling/count_matched_control.R
#
# Count-matched control for the engagement analysis (Figure S12). Every retained
# scene contributes at least 10 fixations, so restricting the analysis to the first
# 10 of each scene holds fixation count constant across trials.

#' Print the correlation between engagement and fixation count
#'
#' One value of each per retained scene: engagement is the total duration of the
#' scene's fixations and fixation count their number, over the scenes that pass
#' the inclusion criteria of `get_engagement_stats()`.
#'
#' @param fixation_data A data.frame with `Scene` and `Duration`, with the first
#'   fixation after scene onset already removed.
#' @param monkey_name Character label printed in the header.
#' @param drop_prefix,min_duration_ms,min_fixations As in `get_engagement_stats()`.
#'
#' @return Invisibly, the `cor.test()` result.
print_engagement_count_correlation <- function(fixation_data, monkey_name,
                                               drop_prefix = "practice",
                                               min_duration_ms = 2000,
                                               min_fixations = 10) {
  scenes <- fixation_data %>%
    filter(!str_starts(Scene, drop_prefix)) %>%
    group_by(Scene) %>%
    summarise(engagement_duration = sum(Duration, na.rm = TRUE),
              n_fixations = dplyr::n(), .groups = "drop") %>%
    filter(engagement_duration >= min_duration_ms, n_fixations >= min_fixations)
  k <- stats::cor.test(scenes$engagement_duration, scenes$n_fixations)
  cat(sprintf("--- %s: engagement and fixation count ---\n", monkey_name))
  cat(sprintf("  %d scenes   r = %.3f  95%% CI [%.3f, %.3f]\n",
              nrow(scenes), k$estimate, k$conf.int[1], k$conf.int[2]))
  invisible(k)
}


#' Take the first n fixations of every scene
#'
#' @param df Modeling data frame (one row per sampled location).
#' @param n_keep Fixations retained per scene (default 10).
#'
#' @return `df` restricted to the first `n_keep` fixations of each scene,
#'   retaining the matched non-fixated sample belonging to each fixation.
make_first_n_data <- function(df, n_keep = 10) {
  out <- df %>% filter(FixationNumber <= n_keep)

  # Each scene must contribute exactly n_keep fixated rows plus their matched
  # non-fixated partners; otherwise the count is not actually held constant.
  stopifnot(all(table(out$Scene) == 2 * n_keep))
  out
}


#' Posterior summary of one fixed effect
#'
#' @param fit A brmsfit.
#' @param term Fixed-effect name without the `b_` prefix.
#' @param label Model label used in the output table.
#' @param monkey_name Subject label.
#'
#' @return One-row data frame with mean, sd, 95% HDI and P(beta > 0).
summarise_term <- function(fit, term, label, monkey_name) {
  v <- as_draws_df(fit)[[paste0("b_", term)]]
  h <- bayestestR::hdi(v, ci = 0.95)
  data.frame(monkey = monkey_name, model = label, term = term,
             n_rows = nrow(fit$data), mean = mean(v), sd = sd(v),
             hdi_low = h$CI_low, hdi_high = h$CI_high, p_gt0 = mean(v > 0))
}


#' Print the count-matched control for one subject
#'
#' Verifies that the cached subset fit was estimated on the data it is paired
#' with, then reports the engagement interactions under both models.
#'
#' @param fit_full,fit_first Fitted models.
#' @param data_first Data used for the first-n subset.
#' @param monkey_name Subject label.
#' @param terms Fixed effects to report.
#'
#' @return Invisibly a data frame with one row per term and model.
get_count_control_stats <- function(fit_full, fit_first, data_first,
                                    monkey_name = "Monkey",
                                    terms = c("Engagement",
                                              "meaning:Engagement",
                                              "salience:Engagement",
                                              "center_proximity:Engagement")) {

  # Guard against a cached fit being paired with data it was not estimated on.
  stopifnot(nrow(fit_first$data) == nrow(data_first),
            isTRUE(all.equal(fit_first$data$Engagement, data_first$Engagement)))

  models <- list(`Full model` = fit_full, `First 10 fixations` = fit_first)

  out <- do.call(rbind, lapply(terms, function(tm) {
    do.call(rbind, lapply(names(models), function(lb)
      summarise_term(models[[lb]], tm, lb, monkey_name)))
  }))

  cat(sprintf("--- %s: engagement effects in the first 10 fixations ---\n",
              monkey_name))
  for (tm in terms) {
    cat(sprintf("  %s\n", tm))
    s <- out[out$term == tm, ]
    for (i in seq_len(nrow(s))) {
      cat(sprintf("    %-19s n = %5d   beta = %+.3f   95%% HDI [%+.3f, %+.3f]   P(beta>0) = %.3f\n",
                  s$model[i], s$n_rows[i], s$mean[i], s$hdi_low[i], s$hdi_high[i], s$p_gt0[i]))
    }
  }

  invisible(out)
}
