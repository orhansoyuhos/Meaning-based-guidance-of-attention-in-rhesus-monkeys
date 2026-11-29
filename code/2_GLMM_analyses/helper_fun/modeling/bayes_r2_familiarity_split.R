# helper_fun/modeling/bayes_r2_familiarity_split.R

#' Incremental Bayesian R2 for meaning and salience, split by scene familiarity
#'
#' Refits the Familiarity model without meaning (and without salience), then
#' computes the drop in Bayesian R2 separately within unfamiliar (novel) and
#' familiar scenes. This is the analysis behind the familiarity-split delta R2
#' values reported in the Results.
#'
#' Results are cached, as in `delta_table_main_effects()`: if the output
#' .rds already exists in the `r2_decomposition` subfolder of `out_dir`, it is
#' returned immediately and the reduced models are not loaded.
#'
#' @param full_fit Fitted Familiarity model (`brmsfit`).
#' @param df Data frame used to fit `full_fit`; must contain `fam_col`.
#' @param out_dir The subject's `R_output` directory; cached output and
#'   reduced-model .rds files are written to its `r2_decomposition` subfolder.
#' @param seed_n Seed passed to `brms::update()` when refitting.
#' @param form_no_meaning `brmsformula` for the model without meaning.
#' @param form_no_salience `brmsformula` for the model without salience.
#' @param fam_col Name of the familiarity column. Default "Familiarity".
#' @param novel_value,familiar_value Values of `fam_col` coding each context.
#' @param ci Credible interval width for the HDI (default 0.95).
#' @param tag Suffix for the cached table and the two reduced-model files, so
#'   that runs on different scene sets cannot overwrite one another. The default
#'   "" adds no suffix.
#'
#' @return A data frame with one row per predictor x context, giving the mean
#'   incremental R2 and its HDI bounds.
delta_r2_familiarity_split <- function(full_fit, df, out_dir, seed_n,
                                       form_no_meaning, form_no_salience,
                                       fam_col = "Familiarity",
                                       novel_value = 0, familiar_value = 1,
                                       ci = 0.95, tag = "") {

  dec_dir <- file.path(out_dir, "r2_decomposition")
  dir.create(dec_dir, showWarnings = FALSE)
  rds_path <- file.path(dec_dir, sprintf("delta_bayes_R2_familiarity_split%s.rds", tag))
  csv_path <- file.path(dec_dir, sprintf("delta_bayes_R2_familiarity_split%s.csv", tag))

  # If already computed, load and skip the reduced models entirely
  if (file.exists(rds_path)) {
    message("Loading existing familiarity-split delta table: ", rds_path)
    return(readRDS(rds_path))
  }

  fit_no_meaning <- load_or_fit_brms(
    file.path(dec_dir, sprintf("familiarity_model_noMeaning%s.rds", tag)),
    quote(update(full_fit, formula. = form_no_meaning,
                 recompile = FALSE, seed = seed_n))
  )

  fit_no_salience <- load_or_fit_brms(
    file.path(dec_dir, sprintf("familiarity_model_noSalience%s.rds", tag)),
    quote(update(full_fit, formula. = form_no_salience,
                 recompile = FALSE, seed = seed_n))
  )

  subsets <- list(
    Unfamiliar = df[df[[fam_col]] == novel_value, , drop = FALSE],
    Familiar   = df[df[[fam_col]] == familiar_value, , drop = FALSE]
  )
  reduced <- list(Meaning = fit_no_meaning, Salience = fit_no_salience)

  rows <- list()
  for (pred in names(reduced)) {
    for (ctx in names(subsets)) {
      nd <- subsets[[ctx]]

      r2_full <- brms::bayes_R2(full_fit, newdata = nd,
                                summary = FALSE, re_formula = NA)
      r2_red  <- brms::bayes_R2(reduced[[pred]], newdata = nd,
                                summary = FALSE, re_formula = NA)

      d   <- as.numeric(r2_full) - as.numeric(r2_red)
      hdi <- bayestestR::hdi(d, ci = ci)

      rows[[length(rows) + 1]] <- data.frame(
        Predictor   = pred,
        Context     = ctx,
        n           = nrow(nd),
        delta_R2    = mean(d),
        delta_R2_sd = sd(d),
        HDI_lower   = hdi$CI_low,
        HDI_upper   = hdi$CI_high
      )
    }
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL

  saveRDS(out, rds_path)
  write.csv(out, csv_path, row.names = FALSE)

  out
}
