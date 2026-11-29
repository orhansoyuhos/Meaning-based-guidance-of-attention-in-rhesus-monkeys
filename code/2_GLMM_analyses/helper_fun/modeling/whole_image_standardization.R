# helper_fun/modeling/whole_image_standardization.R
#
# The Fixation model with the predictors standardized over the whole image.
#
# The Fixation model takes meaning, salience and center proximity
# z-scored across the sampled locations (fixations and their matched non-fixated
# controls), so each coefficient is per standard deviation of the predictor
# among sampled locations.
# ../1_create_GLMM_data/whole_image/create_GLMM_data_wholeimage.py re-expresses
# the same rows per standard deviation of the predictor across the whole image,
# computed over every pixel position of every analyzed scene with the predictor
# evaluated as it is at the sampled locations. The Fixation model is refitted on
# that table and compared with the main fit here.

#' Compare the Fixation model under the two standardizations
#'
#' @param fit_published Fitted Fixation model, predictors z-scored across the
#'   sampled locations (the main fit).
#' @param fit_wholeimage The same model refitted on GLMM_data_wholeimage.csv.
#' @param monkey_name Subject label.
#'
#' @return A data frame with one row per fixed effect: posterior mean, 95% HDI
#'   and P(beta > 0) under each standardization. The Bayes R2 of the fixed
#'   effects for the two fits is attached as attribute `bayes_r2`.
compare_standardizations <- function(fit_published, fit_wholeimage, monkey_name) {

  draws_pub <- as_draws_df(fit_published)
  draws_img <- as_draws_df(fit_wholeimage)
  b_cols <- grep("^b_", names(draws_pub), value = TRUE)
  stopifnot(identical(b_cols, grep("^b_", names(draws_img), value = TRUE)))

  summarise_col <- function(draws, nm, suffix) {
    v <- draws[[nm]]
    h <- bayestestR::hdi(v, ci = 0.95)
    out <- data.frame(mean(v), h$CI_low, h$CI_high, mean(v > 0))
    names(out) <- paste0(c("mean", "hdi_low", "hdi_high", "p_gt0"), "_", suffix)
    out
  }

  out <- do.call(rbind, lapply(b_cols, function(nm) {
    cbind(data.frame(Monkey = monkey_name, Parameter = sub("^b_", "", nm)),
          summarise_col(draws_pub, nm, "published"),
          summarise_col(draws_img, nm, "wholeimage"))
  }))
  rownames(out) <- NULL

  r2 <- c(published  = brms::bayes_R2(fit_published,  re_formula = NA)[1, "Estimate"],
          wholeimage = brms::bayes_R2(fit_wholeimage, re_formula = NA)[1, "Estimate"])
  attr(out, "bayes_r2") <- r2
  out
}

#' Print the comparison as the text quotes it
#'
#' @param comparison Output of `compare_standardizations()`.
print_standardization_comparison <- function(comparison) {
  r2 <- attr(comparison, "bayes_r2")
  cat(sprintf("\n%s: Bayes R2 (fixed effects) sampled locations %.3f, whole image %.3f\n",
              comparison$Monkey[1], r2[["published"]], r2[["wholeimage"]]))
  cat(sprintf("  %-40s %-28s %s\n", "", "sampled locations", "whole image"))
  for (i in seq_len(nrow(comparison))) {
    with(comparison[i, ], cat(sprintf("  %-40s %+.2f [%+.2f, %+.2f]         %+.2f [%+.2f, %+.2f]\n",
                                      Parameter, mean_published, hdi_low_published, hdi_high_published,
                                      mean_wholeimage, hdi_low_wholeimage, hdi_high_wholeimage)))
  }
  invisible(comparison)
}
