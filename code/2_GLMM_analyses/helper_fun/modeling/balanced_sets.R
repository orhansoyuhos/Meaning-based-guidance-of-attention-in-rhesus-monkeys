# helper_fun/modeling/balanced_sets.R
#
# Content-balanced scene sets for the familiarity analysis.
#
# Selects scene subsets on which familiar and unfamiliar scenes agree on all five
# content statistics below at once, for refitting the Familiarity model:
#
#   meaning_mean         mean meaning of the scene
#   meaning_sd           within-scene SD of meaning
#   salience_sd          within-scene SD of salience
#   ms_z                 Fisher-z meaning-salience correlation
#   feature_congestion   visual clutter (Rosenholtz et al., 2007)
#
# Method: cardinality matching (Zubizarreta et al., 2014) via MatchIt (Ho et
# al., 2011) with the HiGHS solver. It selects the largest subsample that
# satisfies explicit balance constraints.
#
# Two constraint levels, both reported:
#
#   0.10  primary.
#   0.05  sensitivity check.
#
# estimand = "ATE": both conditions are balanced toward the full scene pool.
#
# ratio = 1: equal numbers of familiar and unfamiliar scenes.
#
# Mean salience is not computed or matched: the salience maps are normalized
# within each scene.
#
# Selection uses scene statistics only, never the fixation data.
#
# The solver returns the same subset under different seeds, so the sets reproduce
# exactly; no seed is set here.

CONTENT_STATS <- c("meaning_mean", "meaning_sd", "salience_sd", "ms_z",
                   "feature_congestion")

# Filename- and factor-safe key for a constraint level: 0.10 -> "tol100".
.tol_key <- function(tol) sprintf("tol%03d", round(tol * 1000))

#' Select the content-balanced scene sets for each animal
#'
#' @param capsule_dir Path to the capsule root.
#' @param tols Balance constraints in between-scene SD units. The first is the
#'   primary level; the rest are reported as sensitivity.
build_balanced_sets <- function(capsule_dir, tols = c(0.10, 0.05)) {
  cov_dir <- file.path(capsule_dir, "data/images/scene_covariates")

  sc <- read.csv(file.path(cov_dir, "scene_statistics.csv")) |>
    dplyr::left_join(
      read.csv(file.path(cov_dir, "meaning_salience_correlation.csv")) |>
        dplyr::transmute(monkey, scene, ms_z = atanh(ms_corr)),
      by = c("monkey", "scene")) |>
    dplyr::left_join(
      read.csv(file.path(cov_dir, "clutter_rosenholtz.csv")) |>
        dplyr::select(scene, feature_congestion),
      by = "scene")
  stopifnot(!any(is.na(sc$ms_z)), !any(is.na(sc$feature_congestion)))

  models <- lapply(tols, function(tl) list(
    # Labels read "Matched (0.10)" with no "SD" suffix, matching the legends,
    # which give the constraint as a standardized difference.
    key = .tol_key(tl), label = sprintf("Matched (%.2f)", tl),
    tol = tl, on = CONTENT_STATS))

  # Everything the models constrain. Nothing else is tracked: mean salience is
  # not computed (see above), and the low-level image statistics are checked
  # separately (Table S3).
  report <- CONTENT_STATS

  imbalance <- function(d, p, s) vapply(s, function(cc)
    (mean(d[[cc]][d$familiarity == "Familiar"]) -
     mean(d[[cc]][d$familiarity == "Unfamiliar"])) / p[[cc]], numeric(1))

  scenes <- list(); balance <- list()

  for (mk in c("Monkey V", "Monkey I")) {
    d0 <- sc[sc$monkey == mk, ]
    d0$trt <- as.integer(d0$familiarity == "Familiar")
    # Standardization is always by the between-scene SD of the full analyzed set
    # for that animal, so every number below is on one scale and comparable with
    # the untrimmed baseline.
    p <- sapply(report, function(cc) stats::sd(d0[[cc]]))

    f0 <- imbalance(d0, p, report)
    balance[[length(balance) + 1]] <- tibble::tibble(
      monkey = mk, key = "published", label = "All scenes", n = nrow(d0),
      n_fam = sum(d0$familiarity == "Familiar"),
      n_unf = sum(d0$familiarity == "Unfamiliar"),
      statistic = report, imbalance = as.numeric(f0[report]), constrained = FALSE)

    for (m in models) {
      fit <- MatchIt::matchit(
        stats::as.formula(paste("trt ~", paste(m$on, collapse = " + "))),
        data = d0, method = "cardinality", estimand = "ATE", ratio = 1,
        tols = m$tol, std.tols = TRUE, solver = "highs", time = 300)
      cur <- MatchIt::match.data(fit, data = d0)

      f <- imbalance(cur, p, report)
      # MatchIt constrains each condition to the pooled mean, so the difference
      # between conditions can reach twice the tolerance. The bound is checked
      # directly, since the between-condition difference is what is reported.
      stopifnot(max(abs(f[m$on])) <= 2 * m$tol)

      scenes[[length(scenes) + 1]] <- tibble::tibble(
        monkey = mk, scene = cur$scene, key = m$key, label = m$label)
      balance[[length(balance) + 1]] <- tibble::tibble(
        monkey = mk, key = m$key, label = m$label, n = nrow(cur),
        n_fam = sum(cur$familiarity == "Familiar"),
        n_unf = sum(cur$familiarity == "Unfamiliar"),
        statistic = report, imbalance = as.numeric(f[report]),
        constrained = report %in% m$on)
    }
  }

  list(scenes = dplyr::bind_rows(scenes),
       balance = dplyr::bind_rows(balance),
       models = models, report = report, tols = tols)
}


# Console summary: scenes retained and residual imbalance on each tracked
# statistic, for every scene set.
print_balanced_sets <- function(sets) {
  for (mk in c("Monkey V", "Monkey I")) {
    cat(sprintf("\n================ %s ================\n", mk))
    b <- sets$balance[sets$balance$monkey == mk, ]
    n_pub <- b$n[b$key == "published"][1]
    for (k in unique(b$key)) {
      r <- b[b$key == k, ]
      cat(sprintf("  %-16s %3d scenes (%2d familiar, %2d unfamiliar)%s\n",
                  r$label[1], r$n[1], r$n_fam[1], r$n_unf[1],
                  if (k == "published") "" else
                    sprintf("   %.0f%% of all scenes", 100 * r$n[1] / n_pub)))
      for (i in seq_len(nrow(r)))
        cat(sprintf("      %-20s %+.3f%s\n", r$statistic[i], r$imbalance[i],
                    if (r$constrained[i]) "   [balanced]" else ""))
    }
  }
  invisible(sets)
}
