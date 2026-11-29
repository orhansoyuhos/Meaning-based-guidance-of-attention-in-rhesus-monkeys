# helper_fun/modeling/dominance_analysis.R
#
# Dominance analysis of the Fixation model's spatial predictors (Figure S8).
#
# Dominance analysis (Azen & Budescu, 2003) measures each predictor's contribution
# when it is added to every subset of the others.
#
# Three subsets of {meaning, salience, center proximity} are the reduced models
# of the Figure 2G-H decomposition, so they are cached under the same file names
# and neither analysis refits what the other has fitted. The three
# single-predictor models are fitted for this analysis only.
#
# Everything is computed draw by draw on paired posterior samples, so each
# quantity carries an HDI and predictors can be contrasted within a draw.

#' Contribution of each spatial predictor across subsets of the others
#'
#' @param fit_full The fitted Fixation model (all three predictors).
#' @param out_dir Directory holding the animal's cached fits (`R_output`).
#' @param monkey_name Subject label.
#' @param seed_n Seed passed to `update()`.
#'
#' @return Invisibly, a list of two data frames: `increments` (one row per
#'   predictor and model containing it) and `contrasts` (meaning minus salience
#'   with only the two of them in the model, paired posterior).
get_dominance_stats <- function(fit_full, out_dir, monkey_name, seed_n) {

  preds <- c(M = "Meaning", S = "Salience", C = "Center")

  # Each subset keeps the interactions among the predictors it contains, the
  # same way the Figure 2G-H decomposition builds its reduced models. The three
  # pairwise subsets are those reduced models: dropping meaning from
  # meaning * salience * center_proximity leaves salience * center_proximity.
  subsets <- list(
    SC = list(form = bf(Fixated ~ salience * center_proximity + (1 | Scene)),
              file = "fixation_model_no_meaning.rds"),
    MC = list(form = bf(Fixated ~ meaning * center_proximity + (1 | Scene)),
              file = "fixation_model_no_salience.rds"),
    MS = list(form = bf(Fixated ~ meaning * salience + (1 | Scene)),
              file = "fixation_model_no_center_proximity.rds"),
    M  = list(form = bf(Fixated ~ meaning + (1 | Scene)),
              file = "fixation_model_only_meaning.rds"),
    S  = list(form = bf(Fixated ~ salience + (1 | Scene)),
              file = "fixation_model_only_salience.rds"),
    C  = list(form = bf(Fixated ~ center_proximity + (1 | Scene)),
              file = "fixation_model_only_center_proximity.rds")
  )

  # Subset key in the canonical predictor order the fits are stored under.
  # Sorting alphabetically would produce "CM" where the fit is named "MC", and
  # the lookup would return NULL rather than erroring.
  key_of <- function(chars) {
    if (length(chars) == 0) return("NULL")
    paste(names(preds)[names(preds) %in% chars], collapse = "")
  }

  # as.numeric: r2_draws() returns a one-column matrix, which hdi() mishandles.
  r2 <- list("NULL" = 0)
  r2[["MSC"]] <- as.numeric(r2_draws(fit_full))
  for (k in names(subsets)) {
    fit <- load_or_fit_brms(
      file.path(out_dir, "r2_decomposition", subsets[[k]]$file),
      quote(update(fit_full, formula. = subsets[[k]]$form,
                   recompile = FALSE, seed = seed_n))
    )
    # A cached fit must never be paired with a formula it was not estimated on.
    stopifnot(identical(sort(all.vars(formula(fit)$formula)),
                        sort(all.vars(subsets[[k]]$form$formula))))
    r2[[k]] <- as.numeric(r2_draws(fit))
  }
  stopifnot(setequal(names(r2), c("NULL", "M", "S", "C", "MS", "MC", "SC", "MSC")))

  summarise_draws <- function(v, ...) {
    h <- bayestestR::hdi(v, ci = 0.95)
    data.frame(monkey = monkey_name, ..., mean = mean(v),
               hdi_low = h$CI_low, hdi_high = h$CI_high)
  }

  # ---- contribution of each predictor to each model containing it ----
  incr <- list()
  for (p in names(preds)) {
    others <- setdiff(names(preds), p)
    for (n in 0:2) {
      combos <- if (n == 0) list(character(0)) else
        apply(utils::combn(others, n), 2, identity, simplify = FALSE)
      for (cm in combos) {
        d <- r2[[key_of(c(cm, p))]] - r2[[key_of(cm)]]
        incr[[length(incr) + 1]] <- summarise_draws(
          d, predictor = preds[[p]], subset_size = n,
          given = if (length(cm) == 0) "none" else paste(preds[cm], collapse = " + "))
      }
    }
  }
  incr <- do.call(rbind, incr)

  # ---- meaning minus salience, within a draw ----
  # With only the two of them in the model, meaning's gain over salience
  # (r2 MS - r2 S) minus salience's gain over meaning (r2 MS - r2 M) is the
  # difference between the two single-predictor models.
  contr <- summarise_draws(r2[["M"]] - r2[["S"]], comparison = "as the only predictor")
  contr$p_gt0 <- mean((r2[["M"]] - r2[["S"]]) > 0)

  # ---- printed summary (ASCII only; the console is not always UTF-8) ----
  cat(sprintf("--- %s: contribution of each predictor across model subsets ---\n",
              monkey_name))
  cat(sprintf("  model Bayes R2 = %.4f\n", mean(r2[["MSC"]])))
  for (p in preds) {
    cat(sprintf("  %s\n", p))
    s <- incr[incr$predictor == p, ]
    for (i in seq_len(nrow(s)))
      cat(sprintf("    given {%-18s} delta R2 = %+.3f [%+.3f, %+.3f]\n",
                  s$given[i], s$mean[i], s$hdi_low[i], s$hdi_high[i]))
  }
  cat("  meaning minus salience, paired posterior\n")
  cat(sprintf("    %-24s %+.3f [%+.3f, %+.3f]   P(>0) = %.3f\n",
              contr$comparison, contr$mean, contr$hdi_low,
              contr$hdi_high, contr$p_gt0))

  invisible(list(increments = incr, contrasts = contr))
}
