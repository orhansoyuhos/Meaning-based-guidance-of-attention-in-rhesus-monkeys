# helper_fun/modeling/viewing_window_stats.R
#
# Diagnostics for the Engagement measure.
# Reads trial_summary.csv, written by stage 0 (cclab_edf_to_csv.m), which reports
# how each 5 s viewing window was spent.

#' Print how the free-viewing window was allocated
#'
#' Summarizes time spent in fixation, saccade and blink inside the viewing
#' window. Blinks are nested inside saccade events in the EyeLink event scheme,
#' so blink time is contained within the saccade total and must not be added to
#' it. "Unclassified" is the residual after fixation and saccade time.
#'
#' @param trial_summary Data frame read from trial_summary.csv.
#' @param monkey_name Character label printed in the header.
#' @param window_ms Length of the free-viewing window in ms (default 5000).
#' @param drop_prefix Scene prefix to exclude (default "practice").
#'
#' @return Invisibly a one-row data frame of the printed values.
get_viewing_window_stats <- function(trial_summary,
                                     monkey_name = "Monkey",
                                     window_ms = 5000,
                                     drop_prefix = "practice") {

  d <- trial_summary %>%
    filter(!str_starts(Scene, drop_prefix)) %>%
    mutate(unclassified_ms = window_ms - fix_ms - sacc_ms)

  n_fix_all <- mean(d$n_fix_in_image + d$n_fix_margin)

  out <- data.frame(
    monkey           = monkey_name,
    n_trials         = nrow(d),
    fixation_pct     = 100 * mean(d$fix_ms) / window_ms,
    saccade_pct      = 100 * mean(d$sacc_ms) / window_ms,
    blink_ms         = mean(d$blink_ms),
    unclassified_ms  = mean(d$unclassified_ms),
    unclassified_pct = 100 * mean(d$unclassified_ms) / window_ms,
    n_over_100ms     = sum(d$unclassified_ms > 100),
    # Off-image gaze is reported here, over every experimental trial.
    n_fix_margin     = mean(d$n_fix_margin),
    margin_pct       = 100 * mean(d$n_fix_margin) / n_fix_all
  )

  cat(sprintf("--- %s: allocation of the %.0f s viewing window (n = %d trials) ---\n",
              monkey_name, window_ms / 1000, out$n_trials))
  cat(sprintf("  Fixation      : %5.1f%%\n", out$fixation_pct))
  cat(sprintf("  Saccade       : %5.1f%%\n", out$saccade_pct))
  cat(sprintf("  Blink         : %5.1f ms per trial (nested within saccades)\n", out$blink_ms))
  cat(sprintf("  Unclassified  : %5.1f ms per trial (%.1f%%), exceeding 100 ms on %d trial(s)\n",
              out$unclassified_ms, out$unclassified_pct, out$n_over_100ms))
  cat(sprintf("  Off-image     : %5.1f fixations per trial (%.1f%% of fixations)\n",
              out$n_fix_margin, out$margin_pct))

  invisible(out)
}


#' Print the step from raw fixation time to the analyzed Engagement value
#'
#' Engagement is lower than the total fixation time inside the window because
#' two sets of fixations are excluded: those landing on the gray background
#' outside the image, and the first fixation after scene onset. This prints that chain
#' so the reported Engagement values can be reconciled with the 5 s window.
#'
#' @param trial_summary Data frame read from trial_summary.csv.
#' @param kept_scenes Character vector of scenes retained for modeling.
#' @param monkey_name Character label printed in the header.
#'
#' @return Invisibly a one-row data frame of the printed values.
get_engagement_reconciliation <- function(trial_summary, kept_scenes,
                                          monkey_name = "Monkey") {

  d <- trial_summary %>% filter(Scene %in% kept_scenes)

  n_all  <- mean(d$n_fix_in_image + d$n_fix_margin)
  in_win <- mean(d$dur_fix_in_image + d$dur_fix_margin)

  out <- data.frame(
    monkey            = monkey_name,
    n_scenes          = nrow(d),
    fix_in_window_ms  = in_win,
    n_fix_in_window   = n_all,
    margin_ms         = mean(d$dur_fix_margin),
    n_fix_margin      = mean(d$n_fix_margin),
    margin_pct        = 100 * mean(d$n_fix_margin) / n_all,
    on_image_ms       = mean(d$dur_fix_in_image),
    first_fix_ms      = mean(d$first_fix_duration),
    engagement_ms     = mean(d$engagement_ms)
  )

  cat(sprintf("--- %s: from fixation time to Engagement (%d analyzed scenes) ---\n",
              monkey_name, out$n_scenes))
  cat(sprintf("  Fixations beginning in window : %7.1f ms  (%.1f fixations)\n",
              out$fix_in_window_ms, out$n_fix_in_window))
  # No percentage here: the off-image rate is reported by
  # get_viewing_window_stats() over all experimental trials.
  cat(sprintf("  - on gray background          : %7.1f ms  (%.1f fixations)\n",
              out$margin_ms, out$n_fix_margin))
  cat(sprintf("  = on the image                : %7.1f ms\n", out$on_image_ms))
  cat(sprintf("  - first fixation after onset  : %7.1f ms\n", out$first_fix_ms))
  cat(sprintf("  = Engagement                  : %7.1f ms\n", out$engagement_ms))

  invisible(out)
}
