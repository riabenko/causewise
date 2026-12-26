# Local addition to causewise (not in the official package).

# Block placebo interval for the average effect
#
# Every stretch of the pre-treatment period that is as long as the test is held
# out in turn. The model is fitted on the remaining pre-treatment days, with its
# tuning parameters chosen again, and its average effect on the held-out stretch
# is recorded. There was no treatment then, so these placebo effects show the
# size of the model's error. The interval is
#   ATT +/- qt(1 - alpha / 2, df) * RMS(placebo effects)
#   df = floor(pre-treatment days / test days) - 1
# where df + 1 is the number of separate test-length stretches that fit in the
# pre-treatment period. The p-value is that of the matching two-sided t-test.
#
# @param ascm Fitted `augsynth` object
# @param alpha Significance level
# @return List with the interval, p-value, degrees of freedom, RMS and the
#   placebo effects (one per first day of the held-out stretch)
# @noRd
block_placebo <- function(ascm, alpha) {
  wide <- ascm$data
  t0 <- ncol(wide$X)
  test_length <- ncol(wide$y)
  df <- check_block_placebo(t0, test_length)

  placebo_effects <- vapply(seq_len(t0 - test_length + 1), function(first) {
    held_out <- first:(first + test_length - 1)
    placebo <- wide
    placebo$X <- wide$X[, -held_out, drop = FALSE]
    placebo$y <- wide$X[, held_out, drop = FALSE]
    controls <- t(placebo$X[wide$trt == 0, , drop = FALSE])
    treated <- matrix(colMeans(placebo$X[wide$trt == 1, , drop = FALSE]), ncol = 1)
    # No extra_args: they hold the ridge penalty (or number of factors) chosen
    # on the whole pre-treatment period, including the held-out stretch
    fit <- fit_augsynth_internal(
      wide = placebo,
      synth_data = list(Z0 = controls, X0 = controls, Z1 = treated, X1 = treated),
      Z = wide$Z,
      progfunc = ascm$progfunc,
      scm = ascm$scm,
      fixedeff = ascm$fixedeff
    )
    mean(predict(fit, att = TRUE)[(t0 - test_length + 1):t0])
  }, numeric(1))

  att <- mean(predict(ascm, att = TRUE)[(t0 + 1):(t0 + test_length)])
  rms <- sqrt(mean(placebo_effects^2))
  list(
    ci = att + c(-1, 1) * stats::qt(1 - alpha / 2, df) * rms,
    p_value = 2 * stats::pt(-abs(att) / rms, df),
    df = df,
    rms = rms,
    placebo_effects = placebo_effects
  )
}

# Degrees of freedom of the block placebo interval, or an error if the
# pre-treatment period is too short for it
check_block_placebo <- function(pre_length, test_length) {
  df <- floor(pre_length / test_length) - 1
  if (df < 2) {
    stop(
      "method = \"block_placebo\" needs a pre-treatment period at least 3 times as long as the test: ",
      "there are ", pre_length, " pre-treatment periods for a test of ", test_length, ".",
      call. = FALSE
    )
  }
  df
}
