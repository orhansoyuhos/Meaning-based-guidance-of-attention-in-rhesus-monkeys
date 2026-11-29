# helper_fun/plotting/marginal_effects.R

#' Create marginal effects plots in facets (Meaning, Salience, Center proximity)
#'
#' Builds marginal prediction grids for three predictors (meaning, salience,
#' center_proximity) while holding all other predictors at 0 (Z-scaled mean),
#' computes posterior expected predictions (fixed effects only), summarizes them
#' using `summarize_preds()`, and returns a faceted ggplot (one panel per predictor).
#'
#' @param df_GLMM The model's data frame (not used inside the function).
#' @param fit A fitted brms model used with `posterior_epred()`.
#' @param summarize_preds A function that summarizes posterior predictions
#'   (e.g., `summarize_preds(pred_matrix, x_values)`).
#' @param meaning_color Color for the Meaning curve/ribbon.
#' @param saliency_color Color for the Salience curve/ribbon.
#' @param center_proximity_color Color for the Center proximity curve/ribbon.
#' @param x_lims Numeric vector of length 2 giving the x-axis limits (Z units).
#'
#' @return A ggplot object.
#'
#' @examples
#' \dontrun{
#' p <- create_marginal_effects_faceted(df, fit, summarize_preds,
#'                                     meaning_color = "#1b9e77",
#'                                     saliency_color = "#d95f02",
#'                                     center_proximity_color = "#7570b3")
#' }
create_marginal_effects_faceted <- function(df_GLMM,
                                            fit,
                                            summarize_preds,
                                            meaning_color,
                                            saliency_color,
                                            center_proximity_color,
                                            x_lims = c(-3, 3)) {
  
  grid_n <- 100
  
  grid_meaning <- tibble(
    meaning          = seq(x_lims[1], x_lims[2], length.out = grid_n),
    salience         = 0,
    center_proximity = 0,
    Familiarity      = 0
  )
  
  grid_salience <- tibble(
    meaning          = 0,
    salience         = seq(x_lims[1], x_lims[2], length.out = grid_n),
    center_proximity = 0,
    Familiarity      = 0
  )
  
  grid_center_prox <- tibble(
    meaning          = 0,
    salience         = 0,
    center_proximity = seq(x_lims[1], x_lims[2], length.out = grid_n),
    Familiarity      = 0
  )
  
  dpred_meaning  <- posterior_epred(fit, newdata = grid_meaning,     re_formula = NA)
  dpred_salience <- posterior_epred(fit, newdata = grid_salience,    re_formula = NA)
  dpred_center   <- posterior_epred(fit, newdata = grid_center_prox, re_formula = NA)
  
  df_meaning <- summarize_preds(dpred_meaning, grid_meaning$meaning) %>%
    mutate(predictor = "Meaning")
  
  df_salience <- summarize_preds(dpred_salience, grid_salience$salience) %>%
    mutate(predictor = "Salience")
  
  df_center <- summarize_preds(dpred_center, grid_center_prox$center_proximity) %>%
    mutate(predictor = "Center proximity")
  
  legend_breaks <- c("Meaning", "Salience", "Center proximity")
  
  plot_data <- bind_rows(df_meaning, df_salience, df_center) %>%
    mutate(predictor = factor(predictor, levels = legend_breaks))
  
  # Axis labels
  numeric_levels <- c(x_lims[1], 0, x_lims[2])
  text_levels <- c("Low", "Average", "High")
  breaks_x <- seq(x_lims[1], x_lims[2], by = 1)
  labels_x <- as.character(breaks_x)
  for (i in seq_along(numeric_levels)) {
    idx <- which(breaks_x == numeric_levels[i])
    if (length(idx)) labels_x[idx] <- paste0(labels_x[idx], "\n", text_levels[i])
  }
  
  ggplot(plot_data, aes(x = value, y = prob, color = predictor, fill = predictor)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "gray20") +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 0.4) +
    facet_wrap(~ predictor, ncol = 3) +
    scale_x_continuous(
      breaks = breaks_x,
      labels = labels_x,
      expand = expansion(mult = c(0.05, 0.05))
    ) +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = c(0, 0.5, 1),
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    scale_color_manual(
      name   = "Predictor",
      values = c(
        Meaning            = meaning_color,
        Salience           = saliency_color,
        "Center proximity" = center_proximity_color
      ),
      breaks = legend_breaks
    ) +
    scale_fill_manual(
      name   = "Predictor",
      values = c(
        Meaning            = meaning_color,
        Salience           = saliency_color,
        "Center proximity" = center_proximity_color
      ),
      breaks = legend_breaks
    ) +
    labs(x = "Predictors (Z)", y = "Fixation probability") +
    theme_custom() +
    theme(
      # remove facet titles
      strip.text = element_blank(),
      strip.background = element_blank(),
      panel.spacing = unit(0.8, "lines"),
      # legend inside plot
      legend.position      = c(1, 0.01),
      legend.justification = c("right", "bottom"),
      legend.background    = element_rect(fill = alpha("white", 0.9), color = NA),
      legend.margin = margin(1, 1, 1, 1)
    )
}


#' Plot a GLMM interaction as posterior marginal predictions
#'
#' Creates a prediction grid over `var_x` and slices `var_group` at specified
#' levels, computes posterior expected predictions (fixed effects only), and
#' returns a ggplot showing the interaction with uncertainty ribbons.
#'
#' @param fit A fitted brms model used with `posterior_epred()`.
#' @param df A data.frame containing the variables used to define scaling and
#'   to identify other numeric predictors to hold at zero.
#' @param var_x Name of the focal predictor on the x-axis (string).
#' @param var_group Name of the moderator/grouping predictor (string).
#' @param group_is_categorical Logical. If TRUE, treats `var_group` as categorical
#'   (expects `level_list` to be c(0,1) or c(1,0)).
#' @param grid_n Integer. Number of grid points along the x-axis for each slice.
#' @param level_list Numeric vector giving slice levels in Z units (continuous)
#'   or category codes (categorical).
#' @param colors Optional vector of colors for each slice level.
#' @param x_label Optional x-axis label override.
#' @param y_label y-axis label (default "Fixation probability").
#'
#' @return A ggplot object.
#'
#' @examples
#' \dontrun{
#' p <- plot_GLMM_interaction(fit, df, var_x = "meaning", var_group = "salience")
#' }
plot_GLMM_interaction <- function(fit, df,
                                  var_x, var_group,
                                  group_is_categorical = FALSE,
                                  grid_n   = 100,
                                  level_list = c(-2, 0, 2),
                                  colors     = NULL,
                                  x_label    = NULL,
                                  y_label    = "Fixation probability") {
  
  n_levels <- length(level_list)
  
  # Proper label for moderator
  if (var_group == "Familiarity") {
    main_group_label <- "Familiar"
  } else {
    main_group_label <- stringr::str_to_sentence(gsub("_", " ", var_group))
  }
  
  # x-axis range
  if (group_is_categorical) {
    x_lims <- c(-3, 3)
  } else {
    x_lims <- c(-3, 3)
  }
  
  # x-axis tick labeling
  x_tick_points <- c(-3, 0, 3)
  x_tick_labels <- c("Low", "Average", "High")
  
  valid_ticks <- x_tick_points >= x_lims[1] & x_tick_points <= x_lims[2]
  x_tick_points <- x_tick_points[valid_ticks]
  x_tick_labels <- x_tick_labels[valid_ticks]
  
  breaks_x <- seq(floor(x_lims[1]), ceiling(x_lims[2]), by = 1)
  labels_x <- as.character(breaks_x)
  
  for (i in seq_along(x_tick_points)) {
    idx <- which(breaks_x == x_tick_points[i])
    if (length(idx) > 0) {
      labels_x[idx] <- paste0(labels_x[idx], "\n", x_tick_labels[i])
    }
  }
  
  # Labels for moderator levels
  if (group_is_categorical) {
    if (!all(level_list %in% c(0, 1)) || length(level_list) != 2) {
      stop("For categorical groups, level_list must be c(0, 1) or c(1, 0)")
    }
    # Level 0 is labeled "Unfamiliar", as in the main text.
    level_labels <- ifelse(level_list == 0, "Unfamiliar", main_group_label)
    
  } else {
    if (n_levels == 3) {
      x_levels <- c("Low", "Average", "High")
    } else {
      x_levels <- as.character(level_list)
    }
    
    labels_sign <- ifelse(level_list > 0, paste0("+", level_list), as.character(level_list))
    labels_sign[level_list == 0] <- "0"
    level_labels <- paste0(x_levels, " (", labels_sign, ")")
  }
  
  # Convert Z levels to raw numeric values for predictions
  if (group_is_categorical) {
    slice_v <- level_list
  } else {
    g_vals  <- df[[var_group]]
    gm      <- mean(g_vals, na.rm = TRUE)
    gsd     <- sd(g_vals,   na.rm = TRUE)
    slice_v <- gm + gsd * level_list
  }
  
  # Colors
  if (is.null(colors)) {
    default_cols <- c("#00BD96", "#0072BD", "#3C00BD", "gray40", "orange")
    colors <- default_cols[seq_len(n_levels)]
  }
  if (length(colors) != n_levels) {
    stop(paste0("`colors` must be a vector of length ", n_levels))
  }
  names(colors) <- level_labels
  
  # Hold all other numeric model predictors at zero
  fixed_vars <- names(df)[sapply(df, is.numeric) &
                            !names(df) %in% c(var_x, var_group, "Fixated", "Scene")]
  
  grid_df <- tibble(
    !!var_x      := rep(seq(x_lims[1], x_lims[2], length.out = grid_n), times = n_levels),
    !!var_group  := rep(slice_v, each = grid_n),
    slice_level  = factor(rep(level_labels, each = grid_n),
                          levels = level_labels)
  )
  
  # Set remaining numeric predictors = 0   
  for (v in fixed_vars) {
    grid_df[[v]] <- 0
  }
  
  # Posterior predictions
  dpred <- posterior_epred(fit, newdata = grid_df, re_formula = NA)
  
  # Summaries
  plot_df <- grid_df %>%
    mutate(
      prob  = colMeans(dpred),
      lower = apply(dpred, 2, quantile, probs = 0.025),
      upper = apply(dpred, 2, quantile, probs = 0.975)
    )
  
  # Axis titles
  x_axis_title <- ifelse(is.null(x_label),
                         paste0(stringr::str_to_sentence(gsub("_", " ", var_x)), " (Z)"),
                         x_label)
  
  legend_title <- main_group_label
  
  # Plot
  p <- ggplot(plot_df,
              aes_string(x = var_x, y = "prob",
                         color = "slice_level", fill = "slice_level")) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "gray20") +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 0.4) +
    scale_x_continuous(
      name   = x_axis_title,
      limits = x_lims,
      breaks = breaks_x,
      labels = labels_x,
      expand = expansion(mult = c(0.05, 0.05))
    ) +
    scale_y_continuous(
      name   = y_label,
      limits = c(0, 1),
      breaks = c(0, 0.5, 1),
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    scale_color_manual(name = legend_title, values = colors) +
    scale_fill_manual(name = legend_title, values = colors) +
    theme_custom() +
    theme(
      legend.position      = c(0.97, 0.01),
      legend.justification = c("right", "bottom"),
      legend.background    = element_rect(fill = alpha("white", 0.8), color = NA)
    )
  
  return(p)
}


#' Summarize posterior differences in predicted probability across salience levels
#'
#' Computes, for each specified `meaning` level, the posterior distribution of the
#' difference in expected predictions (high salience minus low salience) from a
#' fitted **brms** model. Returns a tidy summary with the posterior mean, the
#' HDI, and the posterior probability that the difference is greater than 0.
#'
#' @param fit A fitted **brms** model.
#' @param ci Credible interval level used for the HDI (default 0.95).
#' @param meaning_levels Numeric vector of meaning values to evaluate.
#' @param salience_levels Length-2 numeric vector giving the low/high salience
#'   values; the difference is computed as `high - low`.
#' @param center_proximity Value(s) for `center_proximity` held constant in `newdata`.
#' @param familiarity Value(s) for `Familiarity` held constant in `newdata`.
#' @param re_formula Random-effects formula passed to `brms::posterior_epred()`
#'   (default `NA` to exclude group-level effects).
#'
#' @return A tibble with one row per `meaning` level and columns:
#'   `meaning`, `mean`, `lower`, `upper`, and `p_gt0` (posterior Pr(dP > 0)).
#'
summ_deltaP <- function(fit,
                        ci = 0.95,
                        meaning_levels = c(-2, 0, 2),
                        salience_levels = c(-2, 2),
                        center_proximity = 0,
                        familiarity = 0,
                        re_formula = NA) {
  
  grid <- tidyr::expand_grid(
    meaning  = meaning_levels,
    salience = salience_levels,
    center_proximity = center_proximity,
    Familiarity = familiarity
  )
  
  ep <- brms::posterior_epred(fit, newdata = grid, re_formula = re_formula)
  
  idx <- split(seq_len(nrow(grid)), grid$meaning)
  
  dP <- lapply(idx, function(ii) {
    i_lows  <- ii[grid$salience[ii] == salience_levels[1]]
    i_highs <- ii[grid$salience[ii] == salience_levels[2]]
    ep[, i_highs] - ep[, i_lows]
  })
  
  dP <- lapply(dP, as.numeric)
  
  out <- lapply(names(dP), function(m) {
    x <- dP[[m]]
    h <- bayestestR::hdi(x, ci = ci)
    tibble::tibble(
      meaning  = as.numeric(m),
      mean     = mean(x, na.rm = TRUE),
      lower    = h$CI_low,
      upper    = h$CI_high,
      p_gt0    = mean(x > 0, na.rm = TRUE)
    )
  })
  
  dplyr::bind_rows(out) %>% dplyr::arrange(meaning)
}


#' Plot predictor density distributions in separate panels (no facets)
#'
#' Creates one density plot per predictor (kernel density estimate), split by
#' `hue_col` (default: "Fixated"), and combines the plots with patchwork. KDEs
#' are precomputed with `density()` so tails can be extended via `cut`.
#'
#' @param df Data frame containing `predictors` and `hue_col`.
#' @param predictors Character vector of predictor column names to plot.
#' @param hue_col Column name used to split distributions (fill/color).
#' @param hue_order Optional factor level order for `hue_col`.
#' @param fixated_colors Named vector of line colors for hue levels.
#' @param fixated_fills Named vector of fill colors for hue levels.
#' @param legend_title Optional legend title; defaults to `hue_col`.
#' @param x_unit Unit label appended to each x-axis in parentheses (default: "Z").
#' @param cut Tail extension in bandwidth units passed to `density()`.
#' @param adjust Bandwidth multiplier passed to `density()`.
#' @param n Grid size passed to `density()`.
#' @param y_limits Optional y-axis limits as `c(ymin, ymax)`. If `NULL`, auto.
#' @param y_breaks Optional numeric vector of y-axis tick marks.
#' @param nrow,ncol Layout for combined plots (passed to `wrap_plots()`).
#' @param legend_panel Integer index of the panel that should display the legend
#'   (default: 3). Other panels hide the legend.
#'
#' @return A patchwork object (combined ggplots).
plot_predictor_distributions <- function(df,
                                         predictors,
                                         hue_col = "Fixated",
                                         hue_order = NULL,
                                         fixated_colors = c("Not fixated" = "black",
                                                            "Fixated" = "#00A651"),
                                         fixated_fills = c("Not fixated" = "black",
                                                           "Fixated" = "#56A756"),
                                         legend_title = NULL,
                                         x_unit = "Z",
                                         cut = 3,
                                         adjust = 1,
                                         n = 512,
                                         y_limits = NULL,
                                         y_breaks = NULL,
                                         nrow = 1,
                                         ncol = NULL,
                                         legend_panel = 3) {
  
  missing_cols <- setdiff(c(hue_col, predictors), names(df))
  if (length(missing_cols) > 0) {
    stop("Missing columns in df: ", paste(missing_cols, collapse = ", "))
  }
  
  df_long <- df |>
    select(all_of(c(hue_col, predictors))) |>
    pivot_longer(
      cols = all_of(predictors),
      names_to = "predictor",
      values_to = "value"
    )
  
  df_long[[hue_col]] <- if (!is.null(hue_order)) {
    factor(df_long[[hue_col]], levels = hue_order)
  } else {
    as.factor(df_long[[hue_col]])
  }
  
  # Relabel Fixated legend levels (supports 0/1 or FALSE/TRUE; any order)
  if (hue_col == "Fixated") {
    levs <- levels(df_long[[hue_col]])
    if (setequal(levs, c("0", "1"))) {
      df_long[[hue_col]] <- factor(df_long[[hue_col]],
                                   levels = c("0", "1"),
                                   labels = c("Not fixated", "Fixated"))
    } else if (setequal(levs, c("FALSE", "TRUE"))) {
      df_long[[hue_col]] <- factor(df_long[[hue_col]],
                                   levels = c("FALSE", "TRUE"),
                                   labels = c("Not fixated", "Fixated"))
    }
  }
  
  # Order panels: meaning, salience, center_proximity, then everything else
  priority <- c("meaning", "salience", "center_proximity")
  ordered_levels <- c(priority[priority %in% predictors], setdiff(predictors, priority))
  df_long$predictor <- factor(df_long$predictor, levels = ordered_levels)
  
  if (is.null(legend_title)) legend_title <- hue_col
  pretty_lab <- function(x) str_to_sentence(str_replace_all(x, "_", " "))
  leg_breaks <- if (hue_col == "Fixated") c("Fixated", "Not fixated") else waiver()

  dens_df <- df_long |>
    filter(!is.na(value)) |>
    group_by(predictor, .data[[hue_col]]) |>
    group_modify(function(.x, .g) {
      d <- density(.x$value, n = n, adjust = adjust, cut = cut, na.rm = TRUE)
      tibble(x = d$x, y = d$y)
    }) |>
    ungroup()
  
  preds <- levels(df_long$predictor)
  
  plots <- lapply(seq_along(preds), function(i) {
    pred <- preds[i]
    dd <- dens_df |> filter(predictor == pred)
    
    x_lab <- if (!is.null(x_unit) && nzchar(x_unit)) {
      paste0(pretty_lab(pred), " (", x_unit, ")")
    } else {
      pretty_lab(pred)
    }
    
    keep_y <- (i == 1)
    show_leg <- (i == legend_panel)
    
    p <- ggplot(
      dd,
      aes(
        x = .data$x,
        y = .data$y,
        fill  = .data[[hue_col]],
        color = .data[[hue_col]]
      )
    ) +
      geom_ribbon(aes(ymin = 0, ymax = .data$y), alpha = 0.42, linewidth = 0) +
      geom_line(linewidth = 0.3, show.legend = FALSE) +
      scale_fill_manual(values = fixated_fills, breaks = leg_breaks, name = legend_title) +
      scale_color_manual(values = fixated_colors, breaks = leg_breaks, name = legend_title) +
      guides(fill = guide_legend(override.aes = list(linewidth = 0.3))) +
      labs(x = x_lab, y = if (keep_y) "Density" else NULL,
           fill = legend_title, color = legend_title) +
      theme_custom() +
      theme(
        panel.background = element_rect(fill = "white", color = NA),
        strip.background = element_rect(fill = "white"),
        # One row along the top of the panel, above the curves
        legend.position = if (show_leg) c(1.02, 1.03) else "none",
        legend.justification = c(1, 1),
        legend.direction = "horizontal",
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.key.width = unit(0.21, "cm"),
        legend.key.height = unit(0.21, "cm"),
        legend.key.spacing.x = unit(1.5, "pt"),
        legend.margin = margin(0, 0, 0, 0),
        legend.text = element_text(size = rel(0.72), margin = margin(l = 1.5)),
        plot.margin = margin(2, 3, 1, 1),
        axis.title.x = element_text(margin = margin(t = 3)),
        axis.title.y = if (keep_y) element_text() else element_blank(),
        axis.text.y  = if (keep_y) element_text() else element_blank(),
        axis.ticks.y = if (keep_y) element_line() else element_blank()
      )
    
    if (!is.null(y_breaks)) {
      if (keep_y) {
        p <- p + scale_y_continuous(breaks = y_breaks)
      } else {
        p <- p + scale_y_continuous(breaks = y_breaks, labels = NULL)
      }
    }
    if (!is.null(y_limits)) {
      stopifnot(is.numeric(y_limits), length(y_limits) == 2)
      p <- p + coord_cartesian(ylim = y_limits)
    }
    
    p
  })
  
  wrap_plots(plots, nrow = nrow, ncol = ncol)
}