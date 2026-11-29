# helper_fun/modeling/bayes_r2_delta.R

#' Drop the calling-frame references a brmsfit carries, before it is cached
#'
#' brms attaches the environment `brm()` was called from to several parts of a
#' fit: through the promises inside the family object's link functions (the
#' large one), the `terms` attribute on `$data`, and the formulas in `$ranef`.
#' `saveRDS()` serializes everything reachable from those. A model fitted inside
#' a function or `lapply()` whose frame also holds another fit is therefore
#' written to disk with a full copy of that other fit inside it.
#'
#' Draws, predictions, R2 and summaries are unaffected (bit-identical with and
#' without stripping). Only environment pointers change, all to the global
#' environment, which is what a top-level fit carries anyway.
#'
#' The family is rebuilt with `do.call(..., envir = globalenv())` so its new
#' promises bind to the global environment rather than to this function's
#' frame, which holds `fit` and would otherwise recreate the problem.
#'
#' @param fit A `brmsfit`.
#' @return The same fit with captured environments replaced.
strip_captured_envs <- function(fit) {
  if (!inherits(fit, "brmsfit")) return(fit)
  refresh_family <- function(fam) {
    if (is.null(fam) || !inherits(fam, "brmsfamily")) return(fam)
    fresh <- do.call(brms::brmsfamily, list(family = fam$family, link = fam$link),
                     envir = globalenv())
    for (nm in names(fam)) if (is.function(fam[[nm]]) && !is.null(fresh[[nm]]))
      fam[[nm]] <- fresh[[nm]]
    fam
  }
  fit$family <- refresh_family(fit$family)
  if (!is.null(fit$formula$family)) fit$formula$family <- refresh_family(fit$formula$family)
  if (inherits(fit$formula$formula, "formula")) environment(fit$formula$formula) <- globalenv()
  tr <- attr(fit$data, "terms")
  if (!is.null(tr)) { environment(tr) <- globalenv(); attr(fit$data, "terms") <- tr }
  if (!is.null(fit$ranef)) {
    if (!is.null(fit$ranef$form)) for (i in seq_along(fit$ranef$form))
      if (inherits(fit$ranef$form[[i]], "formula")) environment(fit$ranef$form[[i]]) <- globalenv()
    if (!is.null(fit$ranef$gcall)) for (i in seq_along(fit$ranef$gcall))
      if (inherits(fit$ranef$gcall[[i]]$allvars, "formula"))
        environment(fit$ranef$gcall[[i]]$allvars) <- globalenv()
  }
  fit
}

#' Load an existing brms model from disk or fit and save it
#'
#' Convenience helper that checks whether `model_file` exists. If it does, loads
#' the model via `readRDS()`. Otherwise, evaluates `fit_expr` in the caller's
#' environment, strips captured environments (see `strip_captured_envs()`),
#' saves the resulting fit with `saveRDS()`, and returns it.
#'
#' @param model_file Path to an .rds file to load/save the fitted model.
#' @param fit_expr A quoted expression that fits (or updates) the model, e.g.
#'   `quote(update(full_fit, formula. = new_form, recompile = FALSE, seed = seed_n))`.
#'
#' @return A fitted model object (whatever `readRDS()` loads or `fit_expr` returns).
#'
#' @examples
#' \dontrun{
#' fit_no_x <- load_or_fit_brms(
#'   "models/no_x.rds",
#'   quote(update(full_fit, formula. = form_no_x, recompile = FALSE, seed = seed_n))
#' )
#' }
load_or_fit_brms <- function(model_file, fit_expr) {
  if (file.exists(model_file)) {
    fit <- readRDS(model_file)
    message("Loaded model: ", model_file)
  } else {
    fit <- eval(fit_expr, envir = parent.frame())
    fit <- strip_captured_envs(fit)
    dir.create(dirname(model_file), recursive = TRUE, showWarnings = FALSE)
    saveRDS(fit, file = model_file)
    message("Saved new model: ", model_file)
  }
  fit
}

#' Draw posterior Bayes R2 values (fixed effects only)
#'
#' Wrapper around `brms::bayes_R2()` that returns draws (not a summary) and
#' excludes random effects via `re_formula = NA`.
#'
#' @param fit A fitted brms model (`brmsfit`).
#'
#' @return A numeric vector (or draws object) of Bayes R2 posterior draws as
#'   returned by `brms::bayes_R2(..., summary = FALSE)`.
#'
#' @examples
#' \dontrun{
#' r2 <- r2_draws(fit)
#' }
r2_draws <- function(fit) {
  brms::bayes_R2(fit, summary = FALSE, re_formula = NA)
}

#' Compute delta Bayes R2 between two models
#'
#' Computes posterior draws of Bayes R2 for `full` and `reduced` (fixed effects
#' only), takes their difference, and summarizes the delta with mean, sd,
#' quantile interval, and HDI interval.
#'
#' @param full A fitted brms model (`brmsfit`) for the full model.
#' @param reduced A fitted brms model (`brmsfit`) for the reduced model.
#' @param ci Credible interval width used by `bayestestR::hdi()` (default 0.95).
#'
#' @return A data.frame with columns:
#'   `mean`, `sd`, `Q2.5`, `Q97.5`, `hdi_lower`, `hdi_upper`.
#'
#' @examples
#' \dontrun{
#' d <- delta_r2(full_fit, reduced_fit)
#' }
delta_r2 <- function(full, reduced, ci = 0.95) {
  d <- r2_draws(full) - r2_draws(reduced)
  h <- bayestestR::hdi(d, ci = ci)
  
  data.frame(
    mean = mean(d),
    sd   = sd(d),
    Q2.5 = as.numeric(quantile(d, 0.025)),
    Q97.5= as.numeric(quantile(d, 0.975)),
    hdi_lower = h$CI_low,
    hdi_upper = h$CI_high
  )
}

#' Build a delta Bayes R2 table for the three main predictors (with caching)
#'
#' Creates one reduced model per predictor by updating `full_fit` with pre-defined
#' formulas that drop the predictor and every interaction containing it, computes
#' delta Bayes R2 for each predictor relative to `full_fit`, and saves both an .rds
#' and .csv output in the `r2_decomposition` subfolder of `out_dir`.
#' If the output .rds already exists, it is loaded and returned.
#'
#' @param full_fit The full fitted brms model (`brmsfit`).
#' @param out_dir The subject's `R_output` directory; cached model fits and delta
#'   tables are stored in its `r2_decomposition` subfolder.
#' @param seed_n Seed passed into `update(..., seed = seed_n)` when fitting reduced models.
#'
#' @details This function assumes the following formula objects exist in the calling
#'   environment: `form_no_meaning`, `form_no_salience`, `form_no_center`.
#'
#' @return A matrix/data.frame created by `rbind()` with one row per predictor
#'   (Meaning, Salience, CenterProximity) and the summary statistics of `delta_r2()`
#'   as columns.
#'
#' @examples
#' \dontrun{
#' tab <- delta_table_main_effects(full_fit, out_dir = "results/models", seed_n = 123)
#' }
delta_table_main_effects <- function(full_fit, out_dir, seed_n) {

  # Reduced fits and the cached delta table are stored in R_output/r2_decomposition/.
  dec_dir <- file.path(out_dir, "r2_decomposition")
  dir.create(dec_dir, showWarnings = FALSE)
  rds_path <- file.path(dec_dir, "delta_bayes_R2_terms_fixed_only.rds")
  csv_path <- file.path(dec_dir, "delta_bayes_R2_terms_fixed_only.csv")
  
  # If already computed, load and skip everything else
  if (file.exists(rds_path)) {
    message("Loading existing delta table: ", rds_path)
    return(readRDS(rds_path))
  }
  
  fit_no_meaning <- load_or_fit_brms(
    file.path(dec_dir, "fixation_model_no_meaning.rds"),
    quote(update(full_fit, formula. = form_no_meaning, recompile = FALSE, seed = seed_n))
  )
  
  fit_no_salience <- load_or_fit_brms(
    file.path(dec_dir, "fixation_model_no_salience.rds"),
    quote(update(full_fit, formula. = form_no_salience, recompile = FALSE, seed = seed_n))
  )
  
  fit_no_center <- load_or_fit_brms(
    file.path(dec_dir, "fixation_model_no_center_proximity.rds"),
    quote(update(full_fit, formula. = form_no_center, recompile = FALSE, seed = seed_n))
  )

  out <- rbind(
    Meaning         = delta_r2(full_fit, fit_no_meaning),
    Salience        = delta_r2(full_fit, fit_no_salience),
    CenterProximity = delta_r2(full_fit, fit_no_center)
  )
  
  saveRDS(out, rds_path)
  write.csv(out, csv_path, row.names = TRUE)
  
  out
}


#' Tidy main predictor delta R2 into percent of total R2
#'
#' Takes a delta-R2 table (as produced by `delta_table_main_effects()`), keeps the
#' main predictors (Meaning, Salience, CenterProximity), and returns a tidy tibble
#' with percent contribution relative to `r2_mean`.
#'
#' @param delta_table A delta table object (matrix/data.frame) with rownames as predictors
#'   and a `mean` column for delta R2.
#' @param r2_mean Numeric scalar: mean Bayes R2 for the full model used as denominator.
#' @param monkey_label Character label used in the output column `Monkey`.
#'
#' @return A tibble with columns: `Monkey`, `Predictor`, `pct`, `pct_lower`,
#'   `pct_upper`: each predictor's delta R2 mean and HDI as a percentage of
#'   `r2_mean`.
#'
#' @examples
#' \dontrun{
#' r2m <- mean(r2_draws(full_fit))
#' tidy <- tidy_delta_main_pct(delta_table, r2_mean = r2m, monkey_label = "Monkey V")
#' }
tidy_delta_main_pct <- function(delta_table, r2_mean, monkey_label) {
  df <- if (!is.null(rownames(delta_table)) && any(rownames(delta_table) != "")) {
    as.data.frame(delta_table) %>%
      tibble::rownames_to_column("Predictor") %>%
      as_tibble()
  } else {
    as_tibble(delta_table)
  }
  
  main_preds <- c("Meaning", "Salience", "CenterProximity")
  
  df %>%
    filter(Predictor %in% main_preds) %>%
    transmute(
      Monkey    = monkey_label,
      Predictor,
      pct       = 100 * (mean / r2_mean),
      pct_lower = 100 * (hdi_lower / r2_mean),
      pct_upper = 100 * (hdi_upper / r2_mean)
    )
}
