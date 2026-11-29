# helper_fun/modeling/content_control_fits.R
#
# Familiarity model refitted on each content-balanced scene set.
#
# The sets come from balanced_sets.R: scene subsets on which familiar and
# unfamiliar agree on all five measured content statistics, at two constraint
# levels (0.10 primary, 0.05 sensitivity). The formula and sampling settings are
# those of the all-scenes Familiarity model, so the fits differ only in which
# scenes enter.
#
#   Fixated ~ meaning * salience * center_proximity * Familiarity + (1 | Scene)
#
# fitted separately for each animal on that animal's matched scenes. Saved under
# each animal's R_output/content_control/.
#
# Interval width is reported beside every estimate.

FAMILIARITY_TERMS <- c(
  "b_Familiarity"                  = "Familiarity",
  "b_meaning:Familiarity"          = "Meaning x familiarity",
  "b_salience:Familiarity"         = "Salience x familiarity",
  "b_center_proximity:Familiarity" = "Center x familiarity")

SUBJECT_BLOCKS <- list(
  list(name = "Monkey V", dir = "Vennie/093025_block1"),
  list(name = "Monkey I", dir = "Isaac/100225_block1"))

.summarise_terms <- function(fit, terms = FAMILIARITY_TERMS) {
  dr <- brms::as_draws_df(fit)
  purrr::imap_dfr(terms, function(label, tm) {
    if (!tm %in% names(dr)) return(NULL)
    v <- dr[[tm]]
    h <- bayestestR::hdi(v, ci = 0.95)
    tibble::tibble(term = label, mean = mean(v), low = h$CI_low, high = h$CI_high,
                   width = h$CI_high - h$CI_low, p_gt0 = mean(v > 0),
                   excl0 = h$CI_low > 0 | h$CI_high < 0)
  })
}


#' Fit the Familiarity model to each content-balanced scene set, per animal
#'
#' @param sets Output of `build_balanced_sets()`.
#' @param capsule_dir Path to the capsule root.
#' @param seed_n Seed passed to `brms::brm()`.
#'
#' @return A data frame of the familiarity terms, one block of rows per animal
#'   and scene set, with the fit on all scenes as the reference.
fit_content_control <- function(sets, capsule_dir, seed_n = 1) {
  out <- list()
  keys <- unique(sets$scenes$key)

  for (s in SUBJECT_BLOCKS) {
    r_out <- file.path(capsule_dir, "data/recordings", s$dir,
                       "secondary_data/R_output")
    dir.create(file.path(r_out, "content_control"), showWarnings = FALSE)
    full <- read.csv(file.path(capsule_dir, "data/recordings", s$dir,
                               "secondary_data/GLMM_data.csv"))

    # The all-scenes fit (familiarity_model.rds) is this animal's reference row.
    pub <- readRDS(file.path(r_out, "familiarity_model.rds"))
    out[[length(out) + 1]] <- .summarise_terms(pub) |>
      dplyr::mutate(monkey = s$name, key = "published", model = "All scenes",
                    n_scene = dplyr::n_distinct(pub$data$Scene),
                    n_obs = nrow(pub$data), .before = 1)

    for (k in keys) {
      label <- sets$scenes$label[sets$scenes$key == k][1]
      keep <- sets$scenes$scene[sets$scenes$key == k & sets$scenes$monkey == s$name]
      df <- full[full$Scene %in% keep, ]
      cat(sprintf("  %-9s %-16s %3d scenes, %5d observations\n",
                  s$name, label, dplyr::n_distinct(df$Scene), nrow(df)))

      # The constraint level is in the filename: the sets differ between levels,
      # so a shared name would silently serve one level's fit for another.
      fit <- load_or_fit_brms(
        file.path(r_out, "content_control",
                  sprintf("familiarity_matched_%s.rds", k)),
        quote(brms::brm(
          formula = Fixated ~ meaning * salience * center_proximity * Familiarity +
            (1 | Scene),
          data = df, family = brms::bernoulli(link = "logit"),
          iter = 6000, warmup = 2000, chains = 4,
          control = list(adapt_delta = 0.95), seed = seed_n)))

      out[[length(out) + 1]] <- .summarise_terms(fit) |>
        dplyr::mutate(monkey = s$name, key = k, model = label,
                      n_scene = dplyr::n_distinct(df$Scene), n_obs = nrow(df),
                      .before = 1)
    }
  }
  dplyr::bind_rows(out)
}
