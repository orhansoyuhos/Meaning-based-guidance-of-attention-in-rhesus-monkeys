# helper_fun/modeling/image_statistics_control.R
#
# Low-level image statistics and the content-matched sets (Tables S3 and S4).
#
# The familiarity analysis is fitted on scenes matched on five content
# statistics (balanced_sets.R). Five low-level image statistics (mean
# luminance, RMS contrast, edge energy, spectral slope and colorfulness) are
# not matched; they are examined in two ways:
#
#   Table S3  Every measured statistic, matched or not, in all analyzed scenes
#             and in each matched set: standardized familiar - unfamiliar
#             difference and a Wilcoxon rank-sum p.
#
#   Table S4  Colorfulness and edge energy are each added to the primary matched
#             Familiarity model as a covariate interacting with each spatial
#             predictor, one fit per statistic, and the familiarity terms are
#             compared.
#
# The five image statistics come from
# code/1_create_GLMM_data/scene_covariates/image_statistics.py.
# They are never matched on; only colorfulness and edge energy enter a model (Table S4).

IMAGE_STATS <- c(luminance    = "Mean luminance",
                 rms_contrast = "RMS contrast",
                 edge_energy  = "Edge energy",
                 sf_slope     = "Spectral slope",
                 colorfulness = "Colorfulness")

CONTENT_LABELS <- c(meaning_mean       = "Average meaning",
                    meaning_sd         = "Meaning SD (within scene)",
                    salience_sd        = "Salience SD (within scene)",
                    ms_z               = "Meaning-salience correlation (z)",
                    feature_congestion = "Visual clutter")


# Scene covariate table: the five content statistics balanced_sets.R matches on
# and the five image statistics it does not, one row per analyzed scene per
# animal. Built the same way balanced_sets.R builds its own.
.scene_covariates <- function(capsule_dir) {
  cov_dir <- file.path(capsule_dir, "data/images/scene_covariates")
  sc <- read.csv(file.path(cov_dir, "scene_statistics.csv")) |>
    dplyr::left_join(
      read.csv(file.path(cov_dir, "meaning_salience_correlation.csv")) |>
        dplyr::transmute(monkey, scene, ms_z = atanh(ms_corr)),
      by = c("monkey", "scene")) |>
    dplyr::left_join(
      read.csv(file.path(cov_dir, "clutter_rosenholtz.csv")) |>
        dplyr::select(scene, feature_congestion),
      by = "scene") |>
    dplyr::left_join(
      read.csv(file.path(cov_dir, "image_statistics.csv")),
      by = "scene")
  stopifnot(!any(is.na(sc[, c(names(CONTENT_LABELS), names(IMAGE_STATS))])))
  sc
}


#' Table S3: familiar - unfamiliar balance on every measured statistic
#'
#' @param sets Output of `build_balanced_sets()`.
#' @param capsule_dir Capsule root.
#'
#' @return Data frame with one row per animal, statistic and scene set:
#'   standardized difference (familiar mean minus unfamiliar mean, over the
#'   between-scene SD of the full analyzed set, so every set is on one scale),
#'   the Wilcoxon rank-sum p, group sizes, and whether the statistic was
#'   constrained by the matching.
compare_image_statistics <- function(sets, capsule_dir) {
  sc <- .scene_covariates(capsule_dir)
  stats <- c(names(CONTENT_LABELS), names(IMAGE_STATS))
  labels <- c(CONTENT_LABELS, IMAGE_STATS)

  rows <- list()
  for (mk in c("Monkey V", "Monkey I")) {
    d0 <- sc[sc$monkey == mk, ]
    p <- sapply(stats, function(cc) stats::sd(d0[[cc]]))

    scene_sets <- list("All scenes" = d0)
    for (m in sets$models) {
      keep <- sets$scenes$scene[sets$scenes$key == m$key & sets$scenes$monkey == mk]
      scene_sets[[m$label]] <- d0[d0$scene %in% keep, ]
    }

    for (cc in stats) for (nm in names(scene_sets)) {
      d <- scene_sets[[nm]]
      f <- d[[cc]][d$familiarity == "Familiar"]
      u <- d[[cc]][d$familiarity == "Unfamiliar"]
      w <- suppressWarnings(stats::wilcox.test(f, u, exact = FALSE))
      rows[[length(rows) + 1]] <- data.frame(
        monkey = mk, statistic = labels[[cc]], set = nm,
        n_familiar = length(f), n_unfamiliar = length(u),
        std_difference = (mean(f) - mean(u)) / p[[cc]],
        wilcoxon_p = w$p.value,
        matched = cc %in% names(CONTENT_LABELS))
    }
  }
  out <- do.call(rbind, rows)
  out$set <- factor(out$set, levels = c("All scenes", vapply(sets$models, `[[`, "", "label")))
  out
}


#' Console view of Table S3, one block per animal
print_image_statistics <- function(tab) {
  for (mk in c("Monkey V", "Monkey I")) {
    cat(sprintf("\n================ %s ================\n", mk))
    b <- tab[tab$monkey == mk, ]
    sets <- levels(b$set)
    cat(sprintf("  %-34s", "statistic"))
    for (s in sets) cat(sprintf(" %18s", s))
    cat("\n")
    for (st in unique(b$statistic)) {
      r <- b[b$statistic == st, ]
      cat(sprintf("  %-34s", paste0(st, if (r$matched[1]) " *" else "")))
      for (s in sets) {
        rr <- r[r$set == s, ]
        cat(sprintf(" %+7.3f (p=%5.3f)", rr$std_difference, rr$wilcoxon_p))
      }
      cat("\n")
    }
    n <- b[b$statistic == b$statistic[1], ]
    cat(sprintf("  %-34s", "scenes (familiar / unfamiliar)"))
    for (s in sets) {
      nn <- n[n$set == s, ]
      cat(sprintf(" %18s", sprintf("%d / %d", nn$n_familiar, nn$n_unfamiliar)))
    }
    cat("\n  * matched statistic\n")
  }
  invisible(tab)
}


# The covariate models' formulas, defined at file level with their environment
# pinned to the global environment. A formula written inline inside a function
# captures that function's frame, and saveRDS() then serializes every object in
# it, including any other brmsfit held there. The general guard is
# strip_captured_envs() in load_or_fit_brms(), which also handles the larger
# route through the family object's promises; pinning the formulas here is an
# additional safeguard.
.COLORFULNESS_FORMULA <- Fixated ~ meaning * salience * center_proximity * Familiarity +
  colorfulness * (meaning + salience + center_proximity) + (1 | Scene)
environment(.COLORFULNESS_FORMULA) <- globalenv()
.EDGE_ENERGY_FORMULA <- Fixated ~ meaning * salience * center_proximity * Familiarity +
  edge_energy * (meaning + salience + center_proximity) + (1 | Scene)
environment(.EDGE_ENERGY_FORMULA) <- globalenv()

# The Table S4 covariates, in the table's order: column of image_statistics.csv,
# label, and formula. Each gets its own fit, never both in one model.
.TABLE_S4_COVARIATES <- list(
  colorfulness = list(label = "Colorfulness", formula = .COLORFULNESS_FORMULA),
  edge_energy  = list(label = "Edge energy",  formula = .EDGE_ENERGY_FORMULA))


#' Table S4: primary matched Familiarity model with colorfulness or edge energy as a covariate
#'
#' Refits the primary matched Familiarity model twice, once with colorfulness and
#' once with edge energy added as a main effect and in two-way interactions with
#' the three spatial predictors. Each covariate is z-scored across the sampled
#' locations of the scenes the model is fitted on; the three spatial predictors
#' keep their all-scenes standardization.
#'
#' @param capsule_dir Capsule root.
#' @param primary_key Key of the primary matched set, e.g. "tol100".
#' @param seed_n Seed for brms.
#'
#' @return Data frame of the familiarity terms of the reported fit, and of the
#'   familiarity and covariate terms of each covariate fit, both animals.
fit_covariate_models <- function(capsule_dir, primary_key, seed_n = 1) {
  img <- read.csv(file.path(capsule_dir, "data/images/scene_covariates",
                            "image_statistics.csv"))
  fam_terms <- c(b_Familiarity                    = "Familiarity",
                 `b_meaning:Familiarity`          = "Meaning x familiarity",
                 `b_salience:Familiarity`         = "Salience x familiarity",
                 `b_center_proximity:Familiarity` = "Center x familiarity")

  summarise <- function(fit, model, mk, terms) {
    dr <- brms::as_draws_df(fit)
    purrr::imap_dfr(terms, function(label, tm) {
      if (!tm %in% names(dr)) return(NULL)
      v <- dr[[tm]]; h <- bayestestR::hdi(v, ci = 0.95)
      tibble::tibble(monkey = mk, model = model, term = label,
                     mean = mean(v), sd = stats::sd(v),
                     low = h$CI_low, high = h$CI_high,
                     p_gt0 = mean(v > 0))
    })
  }

  out <- list()
  for (s in SUBJECT_BLOCKS) {
    r_out <- file.path(capsule_dir, "data/recordings", s$dir,
                       "secondary_data/R_output/content_control")
    ref <- readRDS(file.path(r_out, sprintf("familiarity_matched_%s.rds", primary_key)))
    out[[length(out) + 1]] <- summarise(ref, "Matched (Table S2)", s$name, fam_terms)

    for (cv in names(.TABLE_S4_COVARIATES)) {
      spec <- .TABLE_S4_COVARIATES[[cv]]
      df <- ref$data
      df[[cv]] <- img[[cv]][match(as.character(df$Scene), img$scene)]
      stopifnot(!any(is.na(df[[cv]])))
      df[[cv]] <- as.numeric(scale(df[[cv]]))

      fit <- load_or_fit_brms(
        file.path(r_out, sprintf("familiarity_matched_%s_%s.rds", primary_key, cv)),
        quote(brms::brm(
          formula = spec$formula,
          data = df, family = brms::bernoulli(link = "logit"),
          iter = 6000, warmup = 2000, chains = 4,
          control = list(adapt_delta = 0.95), seed = seed_n)))

      lab <- tolower(spec$label)
      cov_terms <- stats::setNames(
        c(spec$label, paste("Meaning x", lab), paste("Salience x", lab), paste("Center x", lab)),
        c(paste0("b_", cv), paste0("b_meaning:", cv), paste0("b_salience:", cv),
          paste0("b_center_proximity:", cv)))
      out[[length(out) + 1]] <- summarise(fit, paste("Matched +", lab), s$name,
                                          c(fam_terms, cov_terms))
    }
  }
  dplyr::bind_rows(out)
}


#' Console view of Table S4
print_covariate_models <- function(tab) {
  for (mk in c("Monkey V", "Monkey I")) {
    cat(sprintf("\n================ %s ================\n", mk))
    for (m in unique(tab$model)) {
      cat(sprintf("  -- %s --\n", m))
      r <- tab[tab$monkey == mk & tab$model == m, ]
      for (i in seq_len(nrow(r)))
        cat(sprintf("     %-24s %+.3f (SD %.3f) [%+.3f, %+.3f]  P(b>0) = %.3f\n",
                    r$term[i], r$mean[i], r$sd[i], r$low[i], r$high[i], r$p_gt0[i]))
    }
  }
  invisible(tab)
}
