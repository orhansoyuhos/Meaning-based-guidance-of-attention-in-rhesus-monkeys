# helper_fun/plotting/content_control_plots.R
#
# Figures for the content-balanced familiarity analysis.
#
#   plot_content_selection()   Figure S9: scene content before and after
#                              matching, on the five matched statistics
#   plot_content_comparison()  Figure S10: main effects and two-way interactions,
#                              all scenes against the two matched sets, per animal
#   add_contrast_inset()       Figure 4D-I: familiar minus unfamiliar
#                              difference, inset in each interaction panel
#
# Style follows the other supplementary figures: theme_custom(), violin/box
# conventions from Figure S11, and the coefficient layout of Figures S3 and S12
# (terms on the y-axis, fits dodged, firebrick line at zero).

FAM_COLS <- c(Unfamiliar = "#F8766D", Familiar = "#00BFC4")

# Axis ticks at multiples of a step drawn from `mult` x 10^k, ascending until 3
# or 4 of them fall inside [lo, hi]. Unlike scales::extended_breaks(), this
# controls the tick count while keeping the spacing even.
.tick_ladder <- function(lo, hi, mult) {
  steps <- sort(unique(as.vector(outer(mult, 10^(-6:6)))))
  prev <- NULL
  for (st in steps) {
    b <- round(seq(ceiling(lo / st) * st, floor(hi / st) * st, by = st), 10)
    if (length(b) %in% c(3, 4)) return(b)
    if (length(b) < 3) return(if (is.null(prev)) b else prev)
    prev <- b
  }
  prev
}

# Black for all scenes, dark orange for the primary matched set, and a lighter
# tint of the same hue for the stricter sensitivity level.
MODEL_COLS <- c("All scenes"      = "gray15",
                "Matched (0.10)"  = "#D95F02",
                "Matched (0.05)"  = "#FDBF6F")


#' Figure S9: scene content before and after matching.
#'
#' Each statistic in the two conditions, for all analyzed scenes and for the
#' primary matched set. Statistics run across the columns and the animals down
#' the rows, with the value on the x axis, because facet_grid frees the x scale
#' by column and each statistic needs its own scale.
#'
#' Every x axis includes 0 as a tick and extends 5% past the data maximum, with
#' three or four ticks over the data range only; the left margin holds the
#' labels. Each pair is annotated with the group medians, n, and a Wilcoxon
#' rank-sum p (the test used in Figure S11).
#'
#' The meaning-salience correlation is plotted as r; the matching used Fisher z.
plot_content_selection <- function(sets, capsule_dir, out_dir,
                                   width = 170, height = 125) {
  cov_dir <- file.path(capsule_dir, "data/images/scene_covariates")

  sc <- read.csv(file.path(cov_dir, "scene_statistics.csv")) |>
    dplyr::left_join(read.csv(file.path(cov_dir, "meaning_salience_correlation.csv")) |>
                       dplyr::select(monkey, scene, ms_corr),
                     by = c("monkey", "scene")) |>
    dplyr::left_join(read.csv(file.path(cov_dir, "clutter_rosenholtz.csv")) |>
                       dplyr::select(scene, feature_congestion),
                     by = "scene")
  stopifnot(!any(is.na(sc$ms_corr)), !any(is.na(sc$feature_congestion)))

  # Column order: the two within-scene spread measures, then the scene-level
  # average, then the two image-level statistics.
  labs <- c(meaning_sd         = "Meaning SD within scene",
            salience_sd        = "Salience SD within scene",
            meaning_mean       = "Average meaning per scene",
            feature_congestion = "Visual clutter",
            ms_corr            = "Corr(meaning, salience)")

  # Salience maps are stored on a 0-255 scale; the SD is shown on a 0-1 scale.
  # Display only: balance is measured in standardized units, so the rescaling
  # changes no balance figure or model.
  sc$salience_sd <- sc$salience_sd / 255

  # The primary set only (the first level in sets$models), labeled "Matched".
  primary <- sets$models[[1]]
  primary_lab <- "Matched"

  long <- purrr::map_dfr(names(labs), function(st) {
    base <- dplyr::transmute(sc, monkey, scene, familiarity, value = .data[[st]])
    keep <- sets$scenes[sets$scenes$key == primary$key, c("monkey", "scene")]
    dplyr::bind_rows(
      dplyr::mutate(base, sample = "All scenes"),
      dplyr::semi_join(base, keep, by = c("monkey", "scene")) |>
        dplyr::mutate(sample = primary_lab)) |>
      dplyr::mutate(stat = st)
  }) |>
    dplyr::mutate(
      monkey = factor(monkey, levels = c("Monkey V", "Monkey I")),
      familiarity = factor(familiarity, levels = c("Unfamiliar", "Familiar")),
      # Reversed so that "All scenes" prints above the matched set on a y axis,
      # which runs bottom to top.
      sample = factor(sample, levels = c(primary_lab, "All scenes")),
      stat = factor(stat, levels = names(labs), labels = unname(labs)))

  rng <- long |>
    dplyr::group_by(stat) |>
    dplyr::summarise(lo = min(value), hi = max(value), .groups = "drop") |>
    dplyr::mutate(floor0 = pmin(lo, 0), span = hi - floor0,
                  x_med = floor0 - 0.02 * span)

  # Wilcoxon per cell, drawn in the left margin of the panel at the sample's
  # position, between the two median labels of the pair.
  ptab <- long |>
    dplyr::group_by(monkey, sample, stat) |>
    dplyr::summarise(p = stats::wilcox.test(value ~ familiarity,
                                            exact = FALSE)$p.value,
                     .groups = "drop") |>
    dplyr::left_join(dplyr::select(rng, stat, x_med), by = "stat") |>
    dplyr::mutate(y = as.numeric(sample),
                  label = dplyr::case_when(
                    p < 0.0001 ~ "p<0.0001",
                    p < 0.01   ~ sprintf("p=%.4f", p),
                    TRUE       ~ sprintf("p=%.2f", p)))

  # One median per box. With position_dodge(0.9) and two fill levels the boxes
  # sit at the sample position +/- 0.225 on the discrete axis. Each label puts
  # its n on a second line, which costs no width in the narrow left margin.
  medtab <- long |>
    dplyr::group_by(monkey, sample, stat, familiarity) |>
    dplyr::summarise(med = stats::median(value),
                     n = dplyr::n_distinct(scene), .groups = "drop") |>
    dplyr::left_join(dplyr::select(rng, stat, x_med), by = "stat") |>
    dplyr::mutate(y = as.numeric(sample) +
                    ifelse(familiarity == "Unfamiliar", -0.225, 0.225),
                  # Two decimals, three for salience SD, whose small values
                  # would often print alike in the two conditions. "Md" rather
                  # than x-tilde, whose accent depends on the font and device.
                  label = paste0(
                    ifelse(grepl("^Salience SD", stat),
                           sprintf("Md=%.3f", med), sprintf("Md=%.2f", med)),
                    sprintf("\nn=%d", n)))

  full_sd <- sc |>
    tidyr::pivot_longer(dplyr::all_of(names(labs)),
                        names_to = "stat", values_to = "value") |>
    dplyr::mutate(monkey = factor(monkey, levels = c("Monkey V", "Monkey I")),
                  stat = factor(stat, levels = names(labs), labels = unname(labs))) |>
    dplyr::group_by(monkey, stat) |>
    dplyr::summarise(sd_full = stats::sd(value), .groups = "drop")

  cat("Standardized familiar - unfamiliar difference (between-scene SD), and Wilcoxon p\n")
  print(as.data.frame(
    long |>
      dplyr::group_by(monkey, sample, stat) |>
      dplyr::summarise(num = mean(value[familiarity == "Familiar"]) -
                             mean(value[familiarity == "Unfamiliar"]),
                       .groups = "drop") |>
      dplyr::left_join(full_sd, by = c("monkey", "stat")) |>
      dplyr::left_join(dplyr::select(ptab, monkey, sample, stat, p),
                       by = c("monkey", "sample", "stat")) |>
      dplyr::transmute(monkey, stat, sample, d = round(num / sd_full, 3),
                       p = round(p, 4))), row.names = FALSE)

  # Group extent 0.9 of the unit spacing, so the gap between the All scenes and
  # Matched pairs is 0.1 units. Dodge and violin use the same width, and the
  # median offsets above (+/- 0.225) must equal a quarter of it.
  dodge <- ggplot2::position_dodge(width = 0.9)
  fig <- ggplot2::ggplot(long, ggplot2::aes(value, sample, fill = familiarity)) +
    # trim = TRUE: untrimmed tails would run below zero, where an SD or a
    # clutter score cannot lie, and force a negative axis tick.
    ggplot2::geom_violin(trim = TRUE, alpha = 0.45, colour = NA,
                         position = dodge, width = 0.9) +
    ggplot2::geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.6,
                          colour = "gray40", position = dodge) +
    ggplot2::geom_text(data = ptab,
                       ggplot2::aes(x = x_med, y = y, label = label),
                       inherit.aes = FALSE, size = 1.6, hjust = 1,
                       colour = "gray20") +
    ggplot2::geom_text(data = medtab,
                       ggplot2::aes(x = x_med, y = y, label = label,
                                    colour = familiarity),
                       inherit.aes = FALSE, size = 1.6, hjust = 1,
                       show.legend = FALSE) +
    ggplot2::facet_grid(monkey ~ stat, scales = "free_x") +
    ggplot2::scale_fill_manual(values = FAM_COLS) +
    ggplot2::scale_colour_manual(values = FAM_COLS) +
    ggplot2::expand_limits(x = 0) +
    ggplot2::scale_x_continuous(
      expand = ggplot2::expansion(mult = c(0.40, 0.05)),
      # Ticks cover the data only, not the left margin (0.40 data ranges) that holds
      # the median and p labels. With 0.05 on the right, the panel spans 1.45 data
      # ranges, so the data range can be recovered from the limits ggplot passes in.
      # Ticks are multiples of the step, so 0 is among them (expand_limits(x = 0));
      # the finer ladder is a fallback.
      breaks = function(lims) {
        d  <- diff(lims) / 1.45
        lo <- lims[1] + 0.40 * d
        hi <- lims[2] - 0.05 * d
        b  <- .tick_ladder(lo, hi, c(1, 2, 2.5, 5))
        if (!(length(b) %in% c(3, 4)))
          b <- .tick_ladder(lo, hi, c(1, 1.5, 2, 2.5, 3, 4, 5))
        b
      }) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = c(0.5, 0.5))) +
    ggplot2::labs(x = NULL, y = NULL, fill = NULL) +
    theme_custom() +
    ggplot2::theme(
      legend.position = "bottom",
      legend.margin = ggplot2::margin(t = -4, b = -2),
      legend.key.size = ggplot2::unit(3.5, "mm"),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      strip.background = ggplot2::element_rect(fill = "white", linewidth = 0.3),
      strip.text.x = ggplot2::element_text(face = "plain", size = 6),
      strip.text.y = ggplot2::element_text(face = "plain", size = 7.5),
      strip.placement = "outside",
      axis.text.x = ggplot2::element_text(size = 5.5),
      axis.text.y = ggplot2::element_text(size = 6.5),
      panel.spacing.x = ggplot2::unit(1.5, "mm"),
      panel.spacing.y = ggplot2::unit(1.5, "mm"))

  save_plots(plot = fig, base_filename = "figure_S9",
             width = width, height = height, dir_path = out_dir)
  fig
}


#' Figure S10: the main effects and two-way interactions of the Familiarity
#' model for all scenes and the two matched sets, one column per animal.
#'
#' Coefficients are read from the fitted models.
plot_content_comparison <- function(sets, capsule_dir, out_dir,
                                    width = 150, height = 130) {
  terms <- c(
    "b_meaning"                      = "Meaning",
    "b_salience"                     = "Salience",
    "b_center_proximity"             = "Center proximity",
    "b_Familiarity"                  = "Familiarity",
    "b_meaning:salience"             = "Meaning x salience",
    "b_meaning:center_proximity"     = "Meaning x center",
    "b_salience:center_proximity"    = "Salience x center",
    "b_meaning:Familiarity"          = "Meaning x familiarity",
    "b_salience:Familiarity"         = "Salience x familiarity",
    "b_center_proximity:Familiarity" = "Center x familiarity")

  # All scenes first, then each matched set in the order it was defined.
  models <- tibble::tibble(
    key   = c("published", vapply(sets$models, `[[`, character(1), "key")),
    label = c("All scenes", vapply(sets$models, `[[`, character(1), "label")))

  draw <- function(fit, panel, model) {
    dr <- brms::as_draws_df(fit)
    purrr::imap_dfr(terms, function(label, tm) {
      v <- dr[[tm]]
      h <- bayestestR::hdi(v, ci = 0.95)
      tibble::tibble(monkey = panel, model = model, term = label,
                     mean = mean(v), low = h$CI_low, high = h$CI_high)
    })
  }

  d <- purrr::map_dfr(SUBJECT_BLOCKS, function(s) {
    r_out <- file.path(capsule_dir, "data/recordings", s$dir,
                       "secondary_data/R_output")
    purrr::map_dfr(seq_len(nrow(models)), function(i) {
      k <- models$key[i]
      f <- if (k == "published") file.path(r_out, "familiarity_model.rds") else
        file.path(r_out, "content_control",
                  sprintf("familiarity_matched_%s.rds", k))
      draw(readRDS(f), s$name, models$label[i])
    })
  })

  d <- d |> dplyr::mutate(
    monkey = factor(monkey, levels = c("Monkey V", "Monkey I")),
    model = factor(model, levels = models$label),
    term = factor(term, levels = rev(unname(terms))))

  fig <- ggplot2::ggplot(d, ggplot2::aes(mean, term, colour = model, fill = model)) +
    # Faint rules between terms, so a bar is not read against the wrong label.
    ggplot2::geom_hline(yintercept = seq(1.5, length(terms) - 0.5, 1),
                        colour = "gray92", linewidth = 0.25) +
    ggplot2::geom_vline(xintercept = 0, colour = "firebrick", linewidth = 0.5) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = low, xmax = high), height = 0,
                            linewidth = 0.35,
                            position = ggplot2::position_dodge(width = 0.75)) +
    ggplot2::geom_point(shape = 23, size = 1.5, stroke = 0.3,
                        position = ggplot2::position_dodge(width = 0.75)) +
    ggplot2::facet_wrap(~ monkey, nrow = 1) +
    ggplot2::scale_colour_manual(values = MODEL_COLS[levels(d$model)]) +
    ggplot2::scale_fill_manual(values = MODEL_COLS[levels(d$model)]) +
    ggplot2::labs(x = expression(paste("Posterior estimate (", beta, ")")),
                  y = NULL, colour = NULL, fill = NULL) +
    theme_custom() +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1),
                    fill = ggplot2::guide_legend(nrow = 1)) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.key.size = ggplot2::unit(4, "mm"),
      legend.text = ggplot2::element_text(size = 7),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(colour = "gray90"),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      strip.background = ggplot2::element_rect(fill = "white", linewidth = 0.3),
      strip.text = ggplot2::element_text(face = "plain"),
      panel.spacing.x = ggplot2::unit(4, "mm"))

  save_plots(plot = fig, base_filename = "figure_S10",
             width = width, height = height, dir_path = out_dir)
  fig
}


# Short x-axis labels for the contrast insets; "Center proximity" would not fit
# at inset width.
.INSET_X_LAB <- c(meaning = "Meaning", salience = "Salience",
                  center_proximity = "Center")

# Familiar - unfamiliar difference in fixation probability across the range of
# one predictor, drawn as an inset inside that predictor's panel in Figure 4.
# The inset shows the posterior of the difference. Drawn in black because color
# encodes condition in the host panel. The other predictors are held at 0,
# their means, as in plot_GLMM_interaction().
#
# .familiarity_contrast() returns the posterior draws of the difference at one
# value of the predictor; the inset and print_familiarity_contrast() both use it.
.familiarity_contrast <- function(d, var, xv) {
  inv <- function(x) 1 / (1 + exp(-x))
  lp_u <- d$b_Intercept + d[[paste0("b_", var)]] * xv
  lp_f <- lp_u + d$b_Familiarity + d[[paste0("b_", var, ":Familiarity")]] * xv
  inv(lp_f) - inv(lp_u)
}

.contrast_panel <- function(fit, var, grid_n = 120) {
  d <- brms::as_draws_df(fit)

  cc <- purrr::map_dfr(seq(-3, 3, length.out = grid_n), function(xv) {
    v <- .familiarity_contrast(d, var, xv)
    h <- bayestestR::hdi(v, ci = 0.95)
    tibble::tibble(x = xv, y = mean(v), lo = h$CI_low, hi = h$CI_high)
  })

  ggplot2::ggplot(cc, ggplot2::aes(x, y)) +
    # Dashed black zero line, matching the dashed line of the host panel.
    ggplot2::geom_hline(yintercept = 0, colour = "black", linetype = "dashed",
                        linewidth = 0.3) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), fill = "gray30", alpha = 0.25) +
    ggplot2::geom_line(colour = "black", linewidth = 0.45) +
    ggplot2::scale_x_continuous(breaks = c(-3, 0, 3), limits = c(-3, 3)) +
    ggplot2::scale_y_continuous(breaks = scales::breaks_pretty(n = 3)) +
    # Short axis titles to fit the inset (about 20 mm square). The figure
    # legend gives the direction of "Difference" (familiar minus unfamiliar).
    ggplot2::labs(x = .INSET_X_LAB[[var]], y = "Difference") +
    theme_custom() +
    ggplot2::theme(
      # aspect.ratio makes the panel square; the box it is placed in is not.
      aspect.ratio = 1,
      axis.title.x = ggplot2::element_text(size = 5,
                                           margin = ggplot2::margin(t = 0.5)),
      axis.title.y = ggplot2::element_text(size = 5,
                                           margin = ggplot2::margin(r = 0.5)),
      axis.text = ggplot2::element_text(size = 4.5),
      axis.ticks = ggplot2::element_line(linewidth = 0.2),
      panel.grid = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", colour = "gray65",
                                               linewidth = 0.3),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin = ggplot2::margin(1, 2, 1, 1))
}


#' Attach the familiar - unfamiliar contrast inset to an interaction panel.
#'
#' Every panel gets one. Placed in data coordinates at the top left, which the
#' rising curves and the bottom-right legend leave empty.
add_contrast_inset <- function(panel, fit, var) {
  panel + ggplot2::annotation_custom(
    ggplot2::ggplotGrob(.contrast_panel(fit, var)),
    xmin = -3.25, xmax = -0.55, ymin = 0.50, ymax = 1.02)
}


#' Print the familiar - unfamiliar difference at one value of a predictor.
#'
#' The value an inset shows at `at` (in SD units), computed as the inset computes
#' it: posterior mean and 95% HDI of the difference in fixation probability.
print_familiarity_contrast <- function(fit, var, at, monkey_name) {
  v <- .familiarity_contrast(brms::as_draws_df(fit), var, at)
  h <- bayestestR::hdi(v, ci = 0.95)
  cat(sprintf("--- %s: familiar - unfamiliar at %s = %+g SD ---\n", monkey_name, var, at))
  cat(sprintf("  difference in fixation probability %+.3f  95%% HDI [%+.3f, %+.3f]\n",
              mean(v), h$CI_low, h$CI_high))
  invisible(v)
}


