# helper_fun/plotting/engagement_plots.R

#' Plot engagement duration distribution across scenes
#'
#' Aggregates total engagement duration per scene (excluding scenes with a given
#' prefix), filters scenes by minimum duration and minimum fixation count, and
#' returns both the filtered data and a histogram plot of engagement duration.
#' Optionally adds a dashed vertical reference line.
#'
#' @param fixation_data A data.frame containing at least `Scene` and `Duration`.
#' @param y_break Numeric vector of y-axis breaks for the histogram.
#' @param drop_prefix Character prefix used to exclude scenes (default "practice").
#' @param bins Integer number of histogram bins.
#' @param min_duration_ms Minimum total engagement duration (ms) required to retain a scene.
#' @param min_fixations Minimum number of fixations required to retain a scene.
#' @param vline_x Optional numeric x position for a dashed vertical line.
#'
#' @return A list with elements: `data` (filtered per-scene summary) and `plot` (ggplot).
#'
#' @examples
#' \dontrun{
#' out <- plot_engagement_duration(fixation_data, vline_x = 2000)
#' out$plot
#' }
plot_engagement_duration <- function(fixation_data,
                                     y_break = c(0, 5, 10, 15),
                                     drop_prefix = "practice",
                                     bins = 30,
                                     min_duration_ms = 2000,
                                     min_fixations = 10,
                                     vline_x = NULL) {
  stopifnot(all(c("Scene", "Duration") %in% names(fixation_data)))
  
  engagement_df <- fixation_data %>%
    filter(!str_starts(Scene, drop_prefix)) %>%
    group_by(Scene) %>%
    summarise(
      engagement_duration = sum(Duration, na.rm = TRUE),
      n_fixations = dplyr::n(),
      .groups = "drop"
    ) %>%
    filter(
      engagement_duration >= min_duration_ms,
      n_fixations >= min_fixations
    )
  
  n_scenes <- nrow(engagement_df)
  
  p <- ggplot(engagement_df, aes(x = engagement_duration)) +
    geom_histogram(
      bins = bins,
      fill = "gray10",
      color = "white",
      linewidth = 0.15,
      alpha = 1
    ) +
    scale_x_continuous(breaks = c(0, 1000, 2000, 3000, 4000)) +
    scale_y_continuous(breaks = y_break) +
    labs(
      x = "Engagement duration (ms)",
      y = "Number of scenes"
    ) +
    annotate(
      "text",
      x = -Inf, y = Inf,
      label = paste0("N = ", n_scenes),
      hjust = -0.3, vjust = 1.2,
      color = "gray20",
      size = 2.5
    ) +
    theme_custom()
  
  # Optional red dashed vertical line
  vline_height <- 0.9  # 90%
  
  if (!is.null(vline_x) && n_scenes > 0) {
    y_max <- max(ggplot_build(p)$data[[1]]$count, na.rm = TRUE)
    
    p <- p + annotate(
      "segment",
      x = vline_x, xend = vline_x,
      y = 0, yend = vline_height * y_max,
      color = "firebrick",
      linetype = "dashed",
      linewidth = 0.5
    )
  }
  
  list(data = engagement_df, plot = p)
}


#' Plot scene-filtering diagnostics and return cleaned data
#'
#' Creates two histograms (fixation counts and total engaged duration per scene),
#' prints counts of scenes that would be removed under the provided thresholds,
#' and returns both the combined plot and cleaned data (with flagged scenes removed).
#'
#' @param fixation_data A data.frame containing scene and duration columns.
#' @param drop_prefix Optional prefix used to exclude scenes (default "practice").
#' @param min_fixations Minimum number of fixations required to retain a scene.
#' @param min_engaged_ms Minimum total engaged duration (ms) required to retain a scene.
#' @param bins_left Number of bins for the fixation-count histogram.
#' @param bins_right Number of bins for the duration histogram.
#' @param scene_col Name of the scene column (default "Scene").
#' @param duration_col Name of the duration column (default "Duration").
#' @param threshold_color Color for dashed threshold lines.
#'
#' @return A list containing: `plot`, `per_scene`, `data_clean`, `remove_scenes`,
#'   `low_fix_scenes`, `low_dur_scenes`, `removed_fix_tbl`, `removed_dur_tbl`.
#'
#' @examples
#' \dontrun{
#' out <- plot_scene_filter_diagnostics(fixation_data)
#' out$plot
#' }
plot_scene_filter_diagnostics <- function(fixation_data,
                                          drop_prefix = "practice",   
                                          min_fixations = 10,
                                          min_engaged_ms = 2000,
                                          bins_left = 20,
                                          bins_right = 30,
                                          scene_col = "Scene",
                                          duration_col = "Duration",
                                          threshold_color = "gray20") {
  stopifnot(scene_col %in% names(fixation_data),
            duration_col %in% names(fixation_data))
  
  suppressPackageStartupMessages({
    library(dplyr)
    library(stringr)
    library(ggplot2)
    library(patchwork)
  })
  
  # -----------------------------
  # Prep
  # -----------------------------
  df_tmp <- fixation_data %>%
    mutate(
      "{duration_col}" := suppressWarnings(as.numeric(.data[[duration_col]]))
    )
  
  if (!is.null(drop_prefix)) {
    df_tmp <- df_tmp %>%
      filter(!str_starts(.data[[scene_col]], drop_prefix))
  }
  
  n_rows_original <- nrow(df_tmp)
  
  # -----------------------------
  # Per-scene aggregates
  # -----------------------------
  per_scene <- df_tmp %>%
    group_by(.data[[scene_col]]) %>%
    summarise(
      n_fixations = dplyr::n(),
      engaged_ms  = sum(.data[[duration_col]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    rename(Scene = .data[[scene_col]])
  
  low_fix_scenes <- per_scene %>%
    filter(n_fixations < min_fixations) %>%
    pull(Scene)
  
  low_dur_scenes <- per_scene %>%
    filter(engaged_ms < min_engaged_ms) %>%
    pull(Scene)
  
  remove_scenes <- union(low_fix_scenes, low_dur_scenes)
  
  cat(sprintf("Scenes with < %d fixations: %d\n", min_fixations, length(low_fix_scenes)))
  cat(sprintf("Scenes with < %d ms total duration: %d\n", min_engaged_ms, length(low_dur_scenes)))
  cat(sprintf("Scenes removed by either criterion: %d\n", length(remove_scenes)))
  
  # -----------------------------
  # Plots
  # -----------------------------
  p_fix <- ggplot(per_scene, aes(x = n_fixations)) +
    geom_histogram(bins = bins_left, fill = "#4C78A8", color = "white", alpha = 0.9) +
    geom_vline(xintercept = min_fixations, color = threshold_color, linetype = "dashed", linewidth = 0.5) +
    labs(
      x = "Total fixation count",
      y = "Number of scenes"
    ) +
    theme_custom() +
    theme(legend.position = "none")
  
  p_dur <- ggplot(per_scene, aes(x = engaged_ms)) +
    geom_histogram(bins = bins_right, fill = "#F58518", color = "white", alpha = 0.9) +
    geom_vline(xintercept = min_engaged_ms, color = threshold_color, linetype = "dashed", linewidth = 0.5) +
    labs(
      x = "Total fixation duration (ms)",
      y = "Number of scenes"
    ) +
    theme_custom() +
    theme(legend.position = "none")
  
  combined_plot <- p_fix + p_dur + plot_layout(ncol = 2)
  
  # -----------------------------
  # Clean data
  # -----------------------------
  df_clean <- df_tmp %>%
    filter(!.data[[scene_col]] %in% remove_scenes)
  
  cat(sprintf("\nOriginal rows: %d\n", n_rows_original))
  cat(sprintf("Cleaned rows:  %d\n", nrow(df_clean)))
  cat(sprintf("Removed rows:  %d\n", n_rows_original - nrow(df_clean)))
  
  # The removed scenes, one table per criterion
  removed_fix_tbl <- per_scene %>%
    filter(Scene %in% low_fix_scenes) %>%
    arrange(n_fixations)
  
  removed_dur_tbl <- per_scene %>%
    filter(Scene %in% low_dur_scenes) %>%
    arrange(engaged_ms)
  
  
  list(
    plot = combined_plot,
    per_scene = per_scene,
    data_clean = df_clean,
    remove_scenes = remove_scenes,
    low_fix_scenes = low_fix_scenes,
    low_dur_scenes = low_dur_scenes,
    removed_fix_tbl = removed_fix_tbl,
    removed_dur_tbl = removed_dur_tbl
  )
}


#' Engagement duration vs. Familiarity (Wilcoxon; per monkey)
#'
#' Aggregates fixation durations to scene-level engagement duration, joins each
#' scene to Unfamiliar/Familiar labels, prints descriptives, runs a Wilcoxon rank-sum
#' test within each monkey, and optionally returns a violin+box+jitter plot
#' faceted by monkey.

plot_engagement_by_familiarity <- function(fixation_list,
                                           scene_fam_list,
                                           scene_col = "Scene",
                                           duration_col = "Duration",
                                           fam_col = "Familiarity",
                                           drop_prefix = "practice",
                                           min_duration_ms = 2000,
                                           min_fixations = 10,
                                           fam_levels = c(0, 1),
                                           fam_labels = c("Unfamiliar", "Familiar"),
                                           make_plot = TRUE) {
  stopifnot(is.list(fixation_list), is.list(scene_fam_list))
  stopifnot(all(names(fixation_list) %in% names(scene_fam_list)))
  
  # ---- Build combined scene-level dataset ----
  engagement_all <- imap_dfr(fixation_list, function(fix_df, monkey) {
    stopifnot(all(c(scene_col, duration_col) %in% names(fix_df)))
    
    df0 <- fix_df %>%
      filter(!str_starts(.data[[scene_col]], drop_prefix))
    
    engagement_df <- df0 %>%
      group_by(.data[[scene_col]]) %>%
      summarise(
        engagement_duration = sum(.data[[duration_col]], na.rm = TRUE),
        n_fixations = dplyr::n(),
        .groups = "drop"
      ) %>%
      filter(
        engagement_duration >= min_duration_ms,
        n_fixations >= min_fixations
      ) %>%
      mutate(Monkey = monkey)
    
    fam_df <- scene_fam_list[[monkey]]
    stopifnot(all(c(scene_col, fam_col) %in% names(fam_df)))
    
    fam_df2 <- fam_df %>%
      select(all_of(c(scene_col, fam_col))) %>%
      distinct() %>%
      mutate(Monkey = monkey)
    
    engagement_df %>%
      left_join(fam_df2, by = c(scene_col, "Monkey")) %>%
      filter(!is.na(.data[[fam_col]]))
  })
  
  # Standardize familiarity coding
  engagement_all <- engagement_all %>%
    mutate(
      Familiarity = if (is.numeric(.data[[fam_col]]) || is.integer(.data[[fam_col]])) {
        factor(.data[[fam_col]], levels = fam_levels, labels = fam_labels)
      } else {
        factor(.data[[fam_col]])
      }
    )
  
  # ---- Descriptives per monkey ----
  desc <- engagement_all %>%
    group_by(Monkey, Familiarity) %>%
    summarise(
      n_scenes = n(),
      mean = mean(engagement_duration),
      sd = sd(engagement_duration),
      median = median(engagement_duration),
      iqr = IQR(engagement_duration),
      .groups = "drop"
    )
  
  cat("\n==============================\n")
  cat("Engagement duration by Familiarity (scene-level)\n")
  cat("==============================\n")
  print(desc)
  
  # ---- Wilcoxon per monkey ----
  wilcox_summary <- engagement_all %>%
    group_by(Monkey) %>%
    group_modify(function(dat, key) {
      if (length(unique(dat$Familiarity)) < 2) {
        return(tibble(
          W = NA_real_, p = NA_real_,
          n_Unfamiliar = sum(dat$Familiarity == fam_labels[1]),
          n_Familiar = sum(dat$Familiarity == fam_labels[2]),
          median_Unfamiliar = median(dat$engagement_duration[dat$Familiarity == fam_labels[1]], na.rm = TRUE),
          median_Familiar = median(dat$engagement_duration[dat$Familiarity == fam_labels[2]], na.rm = TRUE)
        ))
      }
      
      wt <- wilcox.test(engagement_duration ~ Familiarity, data = dat, exact = FALSE)
      
      tibble(
        W = unname(wt$statistic),
        p = unname(wt$p.value),
        n_Unfamiliar = sum(dat$Familiarity == fam_labels[1]),
        n_Familiar = sum(dat$Familiarity == fam_labels[2]),
        median_Unfamiliar = median(dat$engagement_duration[dat$Familiarity == fam_labels[1]], na.rm = TRUE),
        median_Familiar = median(dat$engagement_duration[dat$Familiarity == fam_labels[2]], na.rm = TRUE)
      )
    }) %>%
    ungroup()
  
  # p above a line joining the two groups in each panel, as plotmath for the italic p
  p_labels <- wilcox_summary %>%
    transmute(Monkey,
              x_from = 1.04, x_to = 1.96, x_mid = 1.5, y_line = 4820, y_text = 4990,
              label = dplyr::case_when(
                p < 0.0001 ~ "italic(p)~'<'~'0.0001'",
                p < 0.01   ~ sprintf("italic(p)~'='~'%.4f'", p),
                TRUE       ~ sprintf("italic(p)~'='~'%.2f'", p)))

  wilcox_summary <- wilcox_summary %>%
    mutate(p = format.pval(p, digits = 3, eps = 1e-4))
  
  cat("\n--- Wilcoxon rank-sum test (per monkey) ---\n")
  print(wilcox_summary)
  
  # ---- Plot ----
  p <- NULL
  if (make_plot) {
    p <- ggplot(engagement_all, aes(x = Familiarity, y = engagement_duration, fill = Familiarity)) +
      geom_violin(trim = FALSE, alpha = 0.3, color = NA) +
      geom_boxplot(width = 0.3, outlier.shape = NA, alpha = 0.6, color = "gray40") +
      geom_jitter(width = 0.15, height = 0, size = 1.2, alpha = 0.3, color = "gray40") +
      geom_segment(data = p_labels, aes(x = x_from, xend = x_to, y = y_line, yend = y_line),
                   inherit.aes = FALSE, color = "gray20", linewidth = 0.3) +
      geom_text(data = p_labels, aes(x = x_mid, y = y_text, label = label),
                inherit.aes = FALSE, parse = TRUE, size = 2.5, color = "gray10") +
      # Monkey V on the left, as in every other figure (alphabetical order would put Isaac first)
      facet_wrap(
        vars(Monkey = factor(Monkey, levels = c("Vennie", "Isaac"))),
        ncol = 2,
        labeller = as_labeller(c(Vennie = "Monkey V", Isaac = "Monkey I"))
      ) +
      scale_y_continuous(labels = scales::comma) +
      labs(x = NULL, y = "Engagement duration (ms)") +
      theme_custom() +
      theme(
        legend.position = "none",
        panel.background = element_rect(fill = "white", color = NA),
        strip.background = element_rect(fill = "white", linewidth = 0.3),
        strip.text = element_text(face = "plain")
      )
  }
  
  invisible(list(
    data = engagement_all,
    descriptives = desc,
    wilcox_summary = wilcox_summary,
    plot = p
  ))
}
