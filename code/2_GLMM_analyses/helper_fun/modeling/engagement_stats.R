# helper_fun/modeling/engagement_stats.R

#' Print engagement-duration filtering stats per scene
#'
#' Aggregates fixation data per scene (excluding scenes with a given prefix),
#' applies minimum thresholds for total engagement duration and fixation count,
#' then prints a short summary of how many scenes were removed and descriptive
#' statistics for the retained scenes.
#'
#' @param fixation_data A data.frame containing at least `Scene` and `Duration`.
#' @param monkey_name Character label printed in the header (default "Monkey").
#' @param drop_prefix Character prefix used to exclude scenes (default "practice").
#' @param min_duration_ms Minimum total engagement duration (ms) required to retain a scene.
#' @param min_fixations Minimum number of fixations required to retain a scene.
#'
#' @return Invisibly returns `NULL`. Called for its printed output (side effects).
#'
#' @examples
#' \dontrun{
#' get_engagement_stats(fixation_data, monkey_name = "Monkey V")
#' }
get_engagement_stats <- function(fixation_data, 
                                 monkey_name = "Monkey",
                                 drop_prefix = "practice", 
                                 min_duration_ms = 2000,
                                 min_fixations = 10) {
  
  # Scenes after prefix drop (the "starting pool")
  base_df <- fixation_data %>%
    filter(!str_starts(Scene, drop_prefix)) %>%
    group_by(Scene) %>%
    summarise(
      engagement_duration = sum(Duration, na.rm = TRUE),
      n_fixations = dplyr::n(),
      .groups = "drop"
    )
  
  n_initial <- nrow(base_df)
  
  # Apply filters
  engagement_df <- base_df %>%
    filter(
      engagement_duration >= min_duration_ms,
      n_fixations >= min_fixations
    )
  
  n_final <- nrow(engagement_df)
  n_removed <- n_initial - n_final
  
  # Breakdown of removals by criterion (a scene can fail both)
  n_removed_duration <- sum(base_df$engagement_duration < min_duration_ms, na.rm = TRUE)
  n_removed_fix      <- sum(base_df$n_fixations < min_fixations, na.rm = TRUE)
  
  cat(sprintf("--- %s Stats ---\n", monkey_name))
  cat(sprintf("Scenes removed: %d (from %d to %d)\n", n_removed, n_initial, n_final))
  cat(sprintf("  Removed for duration < %d ms: %d\n", min_duration_ms, n_removed_duration))
  cat(sprintf("  Removed for n_fixations < %d: %d\n", min_fixations, n_removed_fix))
  
  if (n_final == 0) {
    cat("No scenes remaining after filtering.\n")
    return(invisible(NULL))
  }
  
  # Stats on the retained scenes
  mean_val <- mean(engagement_df$engagement_duration, na.rm = TRUE)
  sd_val   <- sd(engagement_df$engagement_duration, na.rm = TRUE)
  min_val  <- min(engagement_df$engagement_duration, na.rm = TRUE)
  max_val  <- max(engagement_df$engagement_duration, na.rm = TRUE)
  
  cat(sprintf("N scenes: %d\n", n_final))
  cat(sprintf("Mean: %.0f ms\n", mean_val))
  cat(sprintf("SD: %.0f ms\n", sd_val))
  cat(sprintf("Range: [%.0f, %.0f] ms\n", min_val, max_val))
}

#' Print which criterion the excluded scenes failed and how they differ
#'
#' Applies the same inclusion criteria as `get_engagement_stats()`, splits the
#' excluded scenes by the criterion they failed, and compares excluded with
#' retained scenes on the number of fixations and on fixation duration. Each
#' scene contributes one value to each comparison: its number of fixations, and
#' the mean duration of its fixations.
#'
#' @param fixation_data A data.frame containing at least `Scene` and `Duration`,
#'   with the first fixation after scene onset already removed.
#' @param monkey_name Character label printed in the header (default "Monkey").
#' @param drop_prefix Character prefix used to exclude scenes (default "practice").
#' @param min_duration_ms Minimum total engagement duration (ms) required to retain a scene.
#' @param min_fixations Minimum number of fixations required to retain a scene.
#'
#' @return Invisibly returns a one-row data.frame of the printed values.
#'
#' @examples
#' \dontrun{
#' get_exclusion_stats(fixation_data, monkey_name = "Monkey V")
#' }
get_exclusion_stats <- function(fixation_data,
                                monkey_name = "Monkey",
                                drop_prefix = "practice",
                                min_duration_ms = 2000,
                                min_fixations = 10) {

  per_scene <- fixation_data %>%
    filter(!str_starts(Scene, drop_prefix)) %>%
    group_by(Scene) %>%
    summarise(
      engagement_duration = sum(Duration, na.rm = TRUE),
      n_fixations = dplyr::n(),
      mean_duration = mean(Duration, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      short_duration = engagement_duration < min_duration_ms,
      few_fixations  = n_fixations < min_fixations,
      is_excluded    = short_duration | few_fixations
    )

  excluded <- per_scene %>% filter(is_excluded)
  retained <- per_scene %>% filter(!is_excluded)

  out <- data.frame(
    monkey               = monkey_name,
    n_scenes             = nrow(per_scene),
    n_excluded           = nrow(excluded),
    n_both               = sum(excluded$short_duration & excluded$few_fixations),
    n_fixations_only     = sum(excluded$few_fixations & !excluded$short_duration),
    n_duration_only      = sum(excluded$short_duration & !excluded$few_fixations),
    fixations_excluded   = mean(excluded$n_fixations),
    fixations_retained   = mean(retained$n_fixations),
    duration_ms_excluded = mean(excluded$mean_duration),
    duration_ms_retained = mean(retained$mean_duration)
  )

  cat(sprintf("--- %s Excluded Scenes ---\n", monkey_name))
  cat(sprintf("Scenes excluded: %d of %d\n", out$n_excluded, out$n_scenes))
  cat(sprintf("  Failed both criteria: %d\n", out$n_both))
  cat(sprintf("  Failed only n_fixations < %d: %d\n", min_fixations, out$n_fixations_only))
  cat(sprintf("  Failed only duration < %d ms: %d\n", min_duration_ms, out$n_duration_only))
  cat(sprintf("Fixations per scene: %.1f excluded vs %.1f retained\n",
              out$fixations_excluded, out$fixations_retained))
  cat(sprintf("Mean fixation duration: %.0f ms excluded vs %.0f ms retained\n",
              out$duration_ms_excluded, out$duration_ms_retained))

  invisible(out)
}
