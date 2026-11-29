# helper_fun/modeling/brms_collinearity.R

#' Report posterior collinearity and mixing diagnostics for selected brms fixed effects
#'
#' Computes pairwise posterior correlations among selected fixed-effect coefficients
#' (b_ terms) from a brms model and prints mixing diagnostics (R-hat and ESS).
#' Output can be restricted to a set of main predictors, optionally excluding
#' interactions and/or the intercept.
#'
#' @param fit A fitted brms model (typically a `brmsfit`), compatible with
#'   `posterior::as_draws_df()`.
#' @param main_predictors Optional character vector of main predictor names
#'   (e.g., `c("x1","x2","Condition")`). If provided, keeps only b_ terms whose
#'   names start with `b_<predictor>`, which also retains factor level coefficients.
#' @param exclude_interactions Logical. If TRUE, excludes b_ terms containing ":".
#' @param exclude_intercept Logical. If TRUE, excludes `b_Intercept`.
#' @param digits Integer. Number of digits used when printing correlations and R-hat.
#'
#' @return Invisibly returns a list with elements:
#'   `cor_mat`, `pairs_df`, `diag_b`, and `b_terms`.
#'
#' @examples
#' \dontrun{
#' report_posterior_collinearity(fit, main_predictors = c("meaning", "salience"))
#' }
report_posterior_collinearity <- function(
    fit,
    main_predictors = NULL,       # e.g., c("x1","x2","Condition")
    exclude_interactions = TRUE,  # drop b_ terms containing ":" (x1:x2)
    exclude_intercept = TRUE,     # drop b_Intercept
    digits = 3
) {
  
  # --- Draws: fixed effects only ---
  draws  <- as_draws_df(fit)
  b_vars <- grep("^b_", names(draws), value = TRUE)
  
  # --- Select the main-predictor terms ---
  b_use <- b_vars
  
  if (exclude_intercept) {
    b_use <- b_use[!grepl("^b_Intercept$", b_use)]
  }
  if (exclude_interactions) {
    b_use <- b_use[!grepl(":", b_use)]
  }
  
  # If main predictors are supplied, keep only those (by prefix match).
  # This keeps factor-level coefficients like b_trtB when main_predictors includes "trt".
  if (!is.null(main_predictors)) {
    keep <- Reduce(`|`, lapply(main_predictors, function(p) startsWith(b_use, paste0("b_", p))))
    b_use <- b_use[keep]
  }
  
  if (length(b_use) < 1) {
    cat("\n--- Posterior collinearity / mixing summary (main predictors only) ---\n")
    cat("No b_ terms matched your selection.\n")
    return(invisible(list(cor_mat = NULL, pairs_df = NULL, diag_b = NULL, b_terms = b_use)))
  }
  
  # --- Coefficient draws matrix for selected terms ---
  b_mat <- posterior::as_draws_matrix(
    posterior::subset_draws(draws, variable = b_use)
  )
  
  # --- Correlation matrix (only if >= 2 terms) ---
  cor_mat <- NULL
  pairs_df <- NULL
  if (length(b_use) >= 2) {
    cor_mat <- cor(b_mat)
    
    cm <- cor_mat
    cm[lower.tri(cm, diag = TRUE)] <- NA
    
    pairs_df <- data.frame(
      term1 = rep(rownames(cm), times = ncol(cm)),
      term2 = rep(colnames(cm), each  = nrow(cm)),
      r     = as.vector(cm),
      stringsAsFactors = FALSE
    )
    
    pairs_df <- pairs_df[!is.na(pairs_df$r), ]
    pairs_df$abs_r <- abs(pairs_df$r)
    pairs_df <- pairs_df[order(-pairs_df$abs_r), ]
  }
  
  # --- Diagnostics (Rhat/ESS) for selected b_ terms ---
  diag <- posterior::summarise_draws(draws)
  diag_b <- diag[diag$variable %in% b_use, c("variable","rhat","ess_bulk","ess_tail")]
  diag_b <- diag_b[order(diag_b$variable), , drop = FALSE]
  
  # --- Print summary ---
  cat("\n--- Posterior collinearity / mixing summary (main predictors only) ---\n")
  cat("Included b_ terms:\n  ", paste(diag_b$variable, collapse = ", "), "\n", sep = "")
  
  # Print the diagnostics of every included term
  cat("\nDiagnostics for included b_ terms:\n")
  diag_print <- diag_b
  diag_print$rhat     <- round(diag_print$rhat, digits)
  # Round ESS to whole draws in one step: rounding to 0.1 first and again in
  # print() can change the last digit (Table S7).
  diag_print$ess_bulk <- round(diag_print$ess_bulk)
  diag_print$ess_tail <- round(diag_print$ess_tail)
  print(diag_print, row.names = FALSE)
  
  # Correlations (if possible)
  if (is.null(pairs_df)) {
    cat("\nCorrelation matrix not computed (need at least 2 included terms).\n")
    return(invisible(list(cor_mat = cor_mat, pairs_df = pairs_df, diag_b = diag_b, b_terms = b_use)))
  }
  
  cat("\nAll coefficient pairs (upper triangle), sorted by |r|:\n")
  out_df <- pairs_df[, c("term1","term2","r","abs_r")]
  out_df$r     <- round(out_df$r, digits)
  out_df$abs_r <- round(out_df$abs_r, digits)
  print(out_df, row.names = FALSE)
  
  invisible(list(cor_mat = cor_mat, pairs_df = pairs_df, diag_b = diag_b, b_terms = b_use))
}
