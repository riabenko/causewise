# Local addition to causewise (not in the official package).

# Block placebo interval for the average effect
#
# 1. Blocks of consecutive pre-treatment days are held out in turn. The model is
#    fitted on the remaining pre-treatment days, with its tuning parameters
#    chosen again, and its daily errors on the block are recorded. There was no
#    treatment then, so they show the size of the model's error. A block is as
#    long as the test, but at most a sixth of the pre-treatment period, so that
#    enough days are left to fit the model.
# 2. Each day's errors are averaged over the blocks that contain it.
# 3. An AR(1) model with an unknown level is fitted to these daily errors, by
#    restricted likelihood. It says how much the average error of the test days
#    varies around that of the pre-treatment days.
# 4. The interval is ATT +/- h. It averages over all autocorrelations from 0 to
#    0.99, weighted by their likelihood (flat prior), with a t distribution on
#    pre-treatment days - 1 degrees of freedom for each. The p-value is the
#    matching one. A one-sided interval is infinite on the other side.
#
# @param ascm Fitted `augsynth` object
# @param alpha Significance level
# @param sides Sides on which the interval has an end: "lower" for a positive
#   test, "upper" for a negative one, both for a two-sided one
# @return List with the interval, p-value, daily errors and the AR(1) model
# @noRd
block_placebo <- function(ascm, alpha, sides = c("lower", "upper")) {
  stopifnot(length(sides) > 0, sides %in% c("lower", "upper"))
  t0 <- ncol(ascm$data$X)
  test_length <- ncol(ascm$data$y)
  block_length <- check_block_placebo(t0, test_length)

  model <- ar1_error_model(block_placebo_errors(ascm, block_length), test_length)
  att <- mean(predict(ascm, att = TRUE)[(t0 + 1):(t0 + test_length)])
  half <- ar1_half_width(model, alpha / length(sides))
  c(
    list(
      ci = c(
        if ("lower" %in% sides) att - half else -Inf,
        if ("upper" %in% sides) att + half else Inf
      ),
      p_value = if (length(sides) == 2) {
        2 * ar1_tail(model, abs(att))
      } else {
        ar1_tail(model, if (sides == "lower") att else -att)
      },
      block_length = block_length
    ),
    model
  )
}

# Length of the held-out blocks, or an error if the pre-treatment period is too
# short for the interval
check_block_placebo <- function(pre_length, test_length) {
  if (pre_length < max(12, 2 * test_length)) {
    stop(
      "method = \"block_placebo\" needs a pre-treatment period of at least 12 days and twice as long as the test: ",
      "there are ", pre_length, " pre-treatment periods for a test of ", test_length, ".",
      call. = FALSE
    )
  }
  min(test_length, pre_length %/% 6)
}

# Daily errors (actual minus forecast) on every block of pre-treatment days:
# one row per block (first day 1, 2, ...), one column per day of the block
block_placebo_errors <- function(ascm, block_length) {
  wide <- ascm$data
  if (ascm$progfunc == "ridge" && ascm$scm && ascm$fixedeff && is.null(wide$Z)) {
    errors <- tryCatch(
      ridge_block_errors(
        wide$X[wide$trt == 0, , drop = FALSE],
        colMeans(wide$X[wide$trt == 1, , drop = FALSE]),
        block_length
      ),
      error = function(e) NULL
    )
    if (!is.null(errors) && all(is.finite(errors))) {
      return(errors)
    }
  }
  refit_block_errors(ascm, block_length)
}

# The same for any model, with the package's own fit
refit_block_errors <- function(ascm, block_length) {
  wide <- ascm$data
  t0 <- ncol(wide$X)
  t(vapply(seq_len(t0 - block_length + 1), function(first) {
    held_out <- first:(first + block_length - 1)
    placebo <- wide
    placebo$X <- wide$X[, -held_out, drop = FALSE]
    placebo$y <- wide$X[, held_out, drop = FALSE]
    controls <- t(placebo$X[wide$trt == 0, , drop = FALSE])
    treated <- matrix(colMeans(placebo$X[wide$trt == 1, , drop = FALSE]), ncol = 1)
    # No extra_args: they hold the ridge penalty (or number of factors) chosen
    # on the whole pre-treatment period, including the held-out block
    fit <- fit_augsynth_internal(
      wide = placebo,
      synth_data = list(Z0 = controls, X0 = controls, Z1 = treated, X1 = treated),
      Z = wide$Z,
      progfunc = ascm$progfunc,
      scm = ascm$scm,
      fixedeff = ascm$fixedeff
    )
    as.numeric(predict(fit, att = TRUE)[(t0 - block_length + 1):t0])
  }, numeric(block_length)))
}

# AR(1) model of the daily errors, and what it says about the error of the
# average effect. That error is the test days' average error minus the
# pre-treatment days', whose average the model's fixed effects remove.
#
# @param errors Matrix from block_placebo_errors()
# @param test_length Number of test days
# @return List with the daily errors, and for each autocorrelation tried its
#   weight and the standard error of the average effect; df: their degrees of
#   freedom; autocorrelation: the weighted average
# @noRd
ar1_error_model <- function(errors, test_length) {
  t0 <- nrow(errors) + ncol(errors) - 1
  day <- row(errors) + col(errors) - 1
  e <- as.numeric(tapply(errors, factor(day, seq_len(t0)), mean))
  # Averaging over blocks makes the errors a little smaller than those of one fit
  inflation <- sqrt(mean(errors^2) / mean(e[day]^2))

  phi <- c(seq(0, 0.9, 0.02), seq(0.91, 0.99, 0.01))
  contrast <- c(rep(-1 / t0, t0), rep(1 / test_length, test_length))
  lag <- abs(outer(seq_along(contrast), seq_along(contrast), "-"))
  fits <- vapply(phi, function(p) {
    # Errors and level with the autocorrelation taken out
    k <- c(sqrt(1 - p^2), rep(1, t0 - 1))
    ew <- c(e[1], e[-1] - p * e[-t0]) * k
    xw <- c(1, rep(1 - p, t0 - 1)) * k
    level <- sum(xw * ew) / sum(xw^2)
    rss <- sum((ew - level * xw)^2) / (1 - p^2)
    c(
      loglik = -((t0 - 1) * log(1 - p^2) + log(sum(xw^2) / (1 - p^2)) + (t0 - 1) * log(rss)) / 2,
      se = sqrt(rss / (t0 - 1) * drop(contrast %*% p^lag %*% contrast)) * inflation
    )
  }, numeric(2))
  step <- (c(diff(phi), 0) + c(0, diff(phi))) / 2
  weight <- exp(fits["loglik", ] - max(fits["loglik", ])) * step
  weight <- weight / sum(weight)
  list(
    daily_errors = e,
    autocorrelation = sum(weight * phi),
    weight = weight,
    se = fits["se", ],
    df = t0 - 1
  )
}

# Probability of an average effect above x if there is none
ar1_tail <- function(model, x) {
  sum(model$weight * stats::pt(-x / model$se, model$df))
}

# x with ar1_tail(model, x) = p, for p below 0.5
ar1_half_width <- function(model, p) {
  # The answer lies between those for the smallest and the largest standard error
  ends <- range(model$se) * stats::qt(1 - p, model$df)
  if (diff(ends) <= 0) {
    return(ends[1])
  }
  stats::uniroot(function(x) ar1_tail(model, x) - p, ends, extendInt = "downX", tol = 1e-9 * ends[2])$root
}
