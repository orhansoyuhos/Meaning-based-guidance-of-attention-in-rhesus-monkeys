# helper_fun/modeling/state_measures.R
#
# Measures of the animal's general state on each trial, taken before the scene
# appears, and engagement with the part they explain removed. Used by the chunk
# "Engagement and general state". Reads trial_state.csv, written by
# code/0_extract_fixations/extract_trial_state.m.

#' Leave-one-out running rate over valid trials
#'
#' For trial j among the m valid trials, the fraction of events among the valid
#' trials within half_window ranks on either side, with trial j itself left out:
#' (sum over the window of x minus x_j) / (window count - 1). The window is
#' counted in valid trials, not raw trial numbers, and is clipped at the ends of
#' the session. Invalid trials get the value of their neighbors by linear
#' interpolation.
#'
#' @param x Event indicator (0/1) per trial.
#' @param valid Logical; trials that enter the denominator.
#' @param half_window Valid trials on each side of the current one.
#'
#' @return Numeric vector, one rate per trial.
local_rate <- function(x, valid, half_window = 25) {
  x <- as.numeric(x)
  valid <- as.logical(valid)
  x[!valid] <- 0
  xv <- x[valid]
  m <- length(xv)
  stopifnot(m >= 2 * half_window)
  cs <- c(0, cumsum(xv))
  d <- vapply(seq_len(m), function(j) {
    lo <- max(1, j - half_window)
    hi <- min(m, j + half_window)
    (cs[hi + 1] - cs[lo] - xv[j]) / (hi - lo)
  }, numeric(1))
  out <- rep(NA_real_, length(x))
  out[valid] <- d
  idx <- seq_along(out)
  if (any(!valid)) out[!valid] <- approx(idx[valid], d, xout = idx[!valid], rule = 2)$y
  out
}

#' State measures of the trials that showed a scene
#'
#' @param trial_state Data frame read from trial_state.csv (one row per trial started).
#' @param half_window Half-width of the abort-rate window, in trials with acquired fixation.
#'
#' @return Data frame with Scene, AcquisitionTime (ms) and abort_rate, one row per
#'   trial with a scene label.
state_by_scene <- function(trial_state, half_window = 25) {
  ts <- trial_state[order(trial_state$Trial), ]
  ts$abort_rate <- local_rate(ts$Aborted, ts$Acquired == 1, half_window)
  ts <- ts[!is.na(ts$Scene) & ts$Scene != "", c("Scene", "AcquisitionTime", "abort_rate")]
  stopifnot(!anyDuplicated(ts$Scene))
  ts
}

#' Engagement with the part explained by the state measures removed
#'
#' Regresses each analyzed scene's engagement (engagement_ms of trial_summary.csv,
#' the variable the GLMMs use before z-scoring) on log-transformed fixation
#' acquisition time and the local abort rate, and replaces the Engagement column
#' of the GLMM data with the residual, z-scored over the sampled locations as the
#' original Engagement is.
#'
#' @param df_GLMM GLMM data of one animal (GLMM_data.csv).
#' @param trial_summary Data frame read from trial_summary.csv.
#' @param state Output of state_by_scene().
#'
#' @return List: data (df_GLMM with the new Engagement), model (the lm), per_scene.
residualize_engagement <- function(df_GLMM, trial_summary, state) {
  scenes <- unique(df_GLMM$Scene)
  per_scene <- merge(trial_summary[, c("Scene", "engagement_ms")], state, by = "Scene")
  per_scene <- per_scene[per_scene$Scene %in% scenes, ]
  stopifnot(setequal(per_scene$Scene, scenes), !anyDuplicated(per_scene$Scene))

  model <- lm(engagement_ms ~ log1p(pmax(AcquisitionTime, 0)) + abort_rate, data = per_scene)
  per_scene$residual <- resid(model)

  z <- function(v) (v - mean(v)) / sd(v)
  idx <- match(df_GLMM$Scene, per_scene$Scene)
  # The original Engagement column must be engagement_ms z-scored over the rows.
  stopifnot(max(abs(z(per_scene$engagement_ms[idx]) - df_GLMM$Engagement)) < 1e-8)
  out <- df_GLMM
  out$Engagement <- z(per_scene$residual[idx])
  list(data = out, model = model, per_scene = per_scene)
}
