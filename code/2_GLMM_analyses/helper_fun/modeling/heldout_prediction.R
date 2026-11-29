# helper_fun/modeling/heldout_prediction.R
#
# Prediction of fixation selection on data the model has not seen.
#
# The Fixation model is cross-validated over scenes: the scenes are split
# into five folds; for each fold the model is refitted on the other four with the
# main-analysis specification and predicts the held-out fold, so every location is
# predicted once by a model that never saw its scene. Because each scene was
# presented once per block, a held-out scene is also a held-out trial.
#
# Predictions use the fixed effects only (`re_formula = NA`): a held-out scene has
# no estimated random intercept, so the fixed effects are all the model has, and
# the in-sample reference is computed the same way to keep the two comparable.
# It uses the posterior mean prediction, so its point-biserial r can differ in the
# third decimal from the mean of the per-draw values in Table S1.

#' Performance measures for a set of predicted probabilities
#'
#' @param p Predicted probability of fixation for each sampled location.
#' @param fixated 1 for a fixated location, 0 for its matched non-fixated sample.
#'
#' @return A one-row data frame: number of locations, point-biserial correlation
#'   between prediction and outcome, and the area under the ROC curve.
heldout_metrics <- function(p, fixated) {
  stopifnot(length(p) == length(fixated))
  pos <- p[fixated == 1]
  neg <- p[fixated == 0]
  # AUC as the Mann-Whitney statistic, ties counted as half
  ranks <- rank(c(pos, neg))
  auc <- (sum(ranks[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) /
    (length(pos) * length(neg))

  data.frame(
    n = length(p),
    n_fixated = length(pos),
    point_biserial = cor(p, fixated),
    auc = auc
  )
}

#' Posterior mean predicted probability, fixed effects only
#'
#' @param fit A fitted `brmsfit`.
#' @param newdata Data to predict.
#'
#' @return Numeric vector of predicted probabilities.
predict_fixed_only <- function(fit, newdata) {
  colMeans(brms::posterior_epred(fit, newdata = newdata, re_formula = NA))
}

#' Cross-validate the Fixation model over scenes
#'
#' @param df Block-1 model data (`GLMM_data.csv`).
#' @param fit_full The deposited Fixation model for the same subject.
#' @param monkey_name Subject label.
#' @param out_dir Directory for the cached fold fits.
#' @param seed_n Seed for the fold assignment and for the sampler.
#' @param n_folds Number of folds.
#'
#' @return A list with `metrics` (one row per arm), `by_fold` (one row per fold)
#'   and `predictions` (one row per location and arm, for the ROC curves).
run_heldout_prediction <- function(df, fit_full, monkey_name,
                                   out_dir, seed_n = 1, n_folds = 5) {

  stopifnot(nrow(fit_full$data) == nrow(df))
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  arms <- list()
  add_arm <- function(label, p, fixated, fold = NA_integer_) {
    arms[[length(arms) + 1]] <<- data.frame(
      Subject = monkey_name, arm = label, p = p, Fixated = fixated, fold = fold)
  }

  # ---- in sample, the reference the main text reports ----------------------
  add_arm("In sample", predict_fixed_only(fit_full, df), df$Fixated)

  # ---- held-out scenes -----------------------------------------------------
  scenes <- sort(unique(df$Scene))
  set.seed(seed_n)
  fold_of <- setNames(sample(rep_len(seq_len(n_folds), length(scenes))), scenes)
  p_cv <- rep(NA_real_, nrow(df))

  for (k in seq_len(n_folds)) {
    test_scenes <- names(fold_of)[fold_of == k]
    in_test <- df$Scene %in% test_scenes

    fit_k <- load_or_fit_brms(
      file.path(out_dir, sprintf("fixation_model_fold%d.rds", k)),
      quote(brm(
        formula = Fixated ~ meaning * salience * center_proximity + (1 | Scene),
        data    = df[!in_test, ],
        family  = bernoulli(link = "logit"),
        iter    = 6000,
        warmup  = 2000,
        chains  = 4,
        control = list(adapt_delta = 0.95),
        seed    = seed_n
      ))
    )
    # A cached fit must never be paired with data it was not estimated on, and a
    # test scene must never appear in the fit that predicts it.
    stopifnot(nrow(fit_k$data) == sum(!in_test),
              length(intersect(unique(as.character(fit_k$data$Scene)), test_scenes)) == 0)

    p_cv[in_test] <- predict_fixed_only(fit_k, df[in_test, ])
  }
  stopifnot(!any(is.na(p_cv)))
  add_arm("Held-out scenes", p_cv, df$Fixated, unname(fold_of[df$Scene]))

  predictions <- dplyr::bind_rows(arms)
  metrics <- predictions %>%
    dplyr::group_by(Subject, arm) %>%
    dplyr::reframe(heldout_metrics(p, Fixated))
  by_fold <- predictions %>%
    dplyr::filter(!is.na(fold)) %>%
    dplyr::group_by(Subject, fold) %>%
    dplyr::reframe(heldout_metrics(p, Fixated))

  list(metrics = metrics, by_fold = by_fold, predictions = predictions)
}
