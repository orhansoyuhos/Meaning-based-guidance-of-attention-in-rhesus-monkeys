# helper_fun/modeling/temporal_model.R
#
# Figure S5. The Temporal model extends the Fixation model with the order of each
# fixation in the trial, as the Familiarity and Engagement models extend it with
# their moderators:
#
#   Fixated ~ meaning * salience * center_proximity * FixationOrder + (1 | Scene)
#
# FixationOrder groups the retained fixations by their ordinal number in the
# trial: 1-3 (the reference level), 4-6, 7-10 and 11+. FixationNumber counts the
# fixations kept for analysis: the first fixation after scene onset is excluded
# upstream. Every non-fixated sample carries the number of the fixation it is paired
# with, so each group keeps one non-fixated sample per fixation, and the
# predictors keep the standardization of the full data set.

fixation_order_levels <- c("1to3", "4to6", "7to10", "11plus")
fixation_order_labels <- c(`1to3` = "1-3", `4to6` = "4-6", `7to10` = "7-10",
                           `11plus` = "11+")

#' Add the FixationOrder factor, with fixations 1-3 as the reference level
#'
#' @param df Modeling data frame with `FixationNumber` and `Fixated`.
#' @return `df` with a `FixationOrder` factor.
add_fixation_order <- function(df) {
  df$FixationOrder <- factor(as.character(cut(df$FixationNumber, c(0, 3, 6, 10, Inf),
                                              labels = fixation_order_levels)),
                             levels = fixation_order_levels)
  stopifnot(!anyNA(df$FixationOrder))
  # every fixation keeps its non-fixated partner within its group
  counts <- table(df$FixationOrder, df$Fixated)
  stopifnot(all(counts[, "0"] == counts[, "1"]))
  df
}

#' Temporal model: the effect of each predictor for each group of fixations
#'
#' Fits the Temporal model, or loads it from `out_dir`, and prints a summary.
#'
#' @param df A subject's GLMM data (GLMM_data.csv).
#' @param out_dir Directory for the cached fit (R_output/temporal_model).
#' @param monkey_name Subject label.
#' @param seed_n Seed passed to brm().
#'
#' @return Invisibly, a long data frame with one row per group of fixations,
#'   measure and predictor: `beta` (the predictor's effect in that group) and
#'   `change_from_1-3` (its difference from fixations 1-3, the interaction with
#'   FixationOrder), each with posterior mean, 95% HDI and P(> 0).
get_temporal_model_stats <- function(df, out_dir, monkey_name, seed_n) {

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  df <- add_fixation_order(df)
  terms <- c("meaning", "salience", "center_proximity")

  fit <- load_or_fit_brms(
    file.path(out_dir, "temporal_model.rds"),
    quote(brm(
      formula = Fixated ~ meaning * salience * center_proximity * FixationOrder + (1|Scene),
      data    = df,
      family  = bernoulli(link = "logit"),
      iter    = 6000,
      warmup  = 2000,
      chains  = 4,
      control = list(adapt_delta = 0.95),
      seed = seed_n
    ))
  )
  # A cached fit must never be paired with data it was not estimated on.
  stopifnot(nrow(fit$data) == nrow(df),
            isTRUE(all.equal(fit$data$meaning, df$meaning)),
            identical(as.character(fit$data$FixationOrder), as.character(df$FixationOrder)))

  summarise_v <- function(v, ...) {
    h <- bayestestR::hdi(v, ci = 0.95)
    data.frame(monkey = monkey_name, ..., mean = mean(v),
               hdi_low = h$CI_low, hdi_high = h$CI_high, p_gt0 = mean(v > 0))
  }
  n_fix <- table(df$FixationOrder[df$Fixated == 1])

  # effect of each predictor in each group: its coefficient at the reference
  # level plus its interaction with that group
  dr <- as.data.frame(as_draws_df(fit))
  rows <- list()
  for (tm in terms) for (k in fixation_order_levels) {
    base <- dr[[paste0("b_", tm)]]
    change <- if (k == fixation_order_levels[1]) NULL else {
      nm <- paste0("b_", tm, ":FixationOrder", k)
      stopifnot(nm %in% names(dr))
      dr[[nm]]
    }
    rows[[length(rows) + 1]] <- summarise_v(
      if (is.null(change)) base else base + change,
      fixations = fixation_order_labels[[k]], n_fix = as.integer(n_fix[[k]]),
      measure = "beta", term = tm)
    if (!is.null(change))
      rows[[length(rows) + 1]] <- summarise_v(
        change, fixations = fixation_order_labels[[k]], n_fix = as.integer(n_fix[[k]]),
        measure = "change_from_1-3", term = tm)
  }
  out <- do.call(rbind, rows)

  # ---- printed summary (ASCII only; the console is not always UTF-8) ----
  fx <- summary(fit)$fixed
  np <- brms::nuts_params(fit)
  cat(sprintf("--- %s: Temporal model (fixation order) ---\n", monkey_name))
  cat(sprintf("  max Rhat %.4f, min bulk ESS %.0f, min tail ESS %.0f, divergent transitions %d\n",
              max(fx$Rhat), min(fx$Bulk_ESS), min(fx$Tail_ESS),
              as.integer(sum(np$Value[np$Parameter == "divergent__"]))))
  fmt <- function(s) sprintf("%+.3f [%+.3f, %+.3f]", s$mean, s$hdi_low, s$hdi_high)
  for (k in fixation_order_labels) {
    s <- out[out$fixations == k, ]
    cat(sprintf("  fixations %-5s (%d fixations)\n", k, s$n_fix[1]))
    for (tm in terms) {
      ch <- s[s$measure == "change_from_1-3" & s$term == tm, ]
      cat(sprintf("    %-17s beta %s%s\n", tm,
                  fmt(s[s$measure == "beta" & s$term == tm, ]),
                  if (nrow(ch)) paste0("   change from 1-3 ", fmt(ch)) else ""))
    }
  }

  invisible(out)
}
