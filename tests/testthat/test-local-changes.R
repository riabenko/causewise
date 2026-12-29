# Tests for the changes that geoliftlocal makes to causewise

test_that("The faster ridge search gives the errors of the direct formula", {
  set.seed(1)
  direct <- function(lambdas, X_c, X_t, holdout) {
    n_c <- nrow(X_c)
    sapply(lambdas, function(lambda) {
      mean(sapply(seq_len(ncol(X_c) - holdout), function(i) {
        out <- i:(i + holdout - 1)
        X_0 <- X_c[, -out]
        syn <- rep(1 / n_c, n_c)
        weights <- syn + X_0 %*% solve(crossprod(X_0) + lambda * diag(ncol(X_0)), X_t[-out] - crossprod(X_0, syn))
        sum((X_t[out] - t(X_c[, out, drop = FALSE]) %*% weights)^2)
      }))
    })
  }
  lambdas <- 10^(3:-2)
  # More days than controls, and fewer
  for (n_days in c(30, 8)) {
    X_c <- matrix(rnorm(12 * n_days), 12)
    X_t <- matrix(rnorm(n_days))
    for (holdout in c(1, 3)) {
      fast <- get_lambda_errors(lambdas, X_c, X_t, list(), rep(0, 12), holdout, scm = FALSE)
      expect_equal(fast$lambda_errors, direct(lambdas, X_c, X_t, holdout))
    }
  }
})

test_that("The search for an interval's ends goes on beyond the grid", {
  grid <- c(0, seq(-6, 6, length.out = 250))
  search <- function(p_at, ...) {
    out <- extend_search(grid, p_at(grid), centre = 0, rms = 1, alpha = 0.05, p_at, ...)
    range(out$effects[out$pvalues >= 0.05])
  }
  # Ends inside the grid: nothing changes
  inside <- function(x) ifelse(abs(x) < 3, 1, 0)
  expect_identical(extend_search(grid, inside(grid), 0, 1, 0.05, inside)$effects, grid)
  # Ends beyond it, found to within the relative resolution of the grid (0.8%)
  expect_equal(search(function(x) ifelse(x > -20 & x < 40, 1, 0)), c(-20, 40), tolerance = 0.01)
  # Nothing rejected up to the limit
  expect_equal(search(function(x) ifelse(x > -20, 1, 0))[2], Inf)
  expect_equal(search(function(x) ifelse(x > -60 & x < 3, 1, 0))[1], -Inf)
  # Only the side asked for
  expect_equal(search(function(x) rep(1, length(x)), sides = "lower"), c(-Inf, 6))
})

test_that("GeoLift() leaves an end open when the data don't limit it", {
  d <- read_test()
  run <- function(...) suppressMessages(GeoLift(
    data = d, locations = c("chicago", "portland"), treatment_start_time = 91,
    treatment_end_time = 105, ConfidenceIntervals = TRUE, conformal_type = "block",
    grid_size = 20, ...
  ))
  # The smallest block p-value is 1 / 105, so nothing is rejected at this level
  open <- run(alpha = 0.005)
  expect_equal(c(open$lower_bound, open$upper_bound), c(-Inf, Inf))
  expect_message(print(open), "(-Inf, Inf)", fixed = TRUE)
  # A one-sided test leaves its open side as it is
  one_sided <- run(alpha = 0.005, stat_test = "Positive")
  expect_equal(one_sided$lower_bound, -Inf)
  expect_true(is.finite(one_sided$upper_bound))
})

test_that("Block placebo matches separate fits with each block held out", {
  d <- read_test()
  d <- d[d$time <= 45, ]
  locations <- c("chicago", "portland")
  start <- 36
  pre_length <- start - 1
  test_length <- 10
  len <- 5   # a sixth of the pre-treatment period
  for (model in c("none", "Ridge")) {
    g <- GeoLift(
      data = d, locations = locations, treatment_start_time = start,
      treatment_end_time = 45, model = model, alpha = 0.1, ns = 10,
      ConfidenceIntervals = TRUE, method = "block_placebo", scale_controls = FALSE
    )
    errors <- t(sapply(1:(pre_length - len + 1), function(first) {
      pre <- d[d$time < start, ]
      held_out <- first:(first + len - 1)
      pre$time <- match(pre$time, c(setdiff(1:pre_length, held_out), held_out))
      fit <- ASCMExecution(
        data = pre, treatment_locations = locations, model = model,
        treatment_start_time = start - len, treatment_end_time = pre_length
      )$augsynth_model
      predict(fit, att = TRUE)[(start - len):pre_length]
    }))
    bp <- g$block_placebo
    expect_equal(bp$block_length, len)
    expect_equal(bp$df, pre_length - 1)
    day <- row(errors) + col(errors) - 1
    expect_equal(bp$daily_errors, as.vector(tapply(errors, day, mean)), tolerance = 1e-5)
    # Fast and general refits agree
    expect_equal(block_placebo_errors(g$results, len), unname(errors), tolerance = 1e-5)
    expect_equal(refit_block_errors(g$results, len), unname(errors), tolerance = 1e-5)

    att <- g$inference$ATT
    ci <- c(g$inference$Lower.Conf.Int, g$inference$Upper.Conf.Int)
    expect_equal(mean(ci), att)
    # The p-value of an effect at the end of the interval is alpha
    tail <- function(x) sum(bp$weight * pt(-abs(x) / bp$se, bp$df))
    expect_equal(2 * tail(ci[2] - att), 0.1, tolerance = 1e-6)
    expect_equal(g$inference$pvalue, 2 * tail(att))
    expect_equal(g$upper_bound, ci[2] * test_length * 2)
    expect_no_error(suppressMessages(print(summary(g))))
  }
  expect_equal(
    ConfIntervals(g$results, 36, 45, alpha = 0.1, stat_func = NULL, method = "block_placebo",
      grid_size = NULL, conformal_type = NULL, ns = NULL),
    ci
  )
})

test_that("The AR(1) model gives the standard error of generalised least squares", {
  set.seed(1)
  e <- as.numeric(arima.sim(list(ar = 0.6), 40))
  model <- ar1_error_model(matrix(e, ncol = 1), 7)
  phi <- c(seq(0, 0.9, 0.02), seq(0.91, 0.99, 0.01))
  for (k in c(1, 31, 50)) {
    R <- phi[k]^abs(outer(1:47, 1:47, "-"))
    inv <- solve(R[1:40, 1:40])
    level <- sum(inv %*% e) / sum(inv)
    s2 <- drop(t(e - level) %*% inv %*% (e - level)) / 39
    a <- rep(c(-1 / 40, 1 / 7), c(40, 7))
    expect_equal(model$se[k], sqrt(s2 * drop(t(a) %*% R %*% a)))
  }
  expect_equal(sum(model$weight), 1)
  expect_equal(ar1_tail(model, ar1_half_width(model, 0.05)), 0.05, tolerance = 1e-6)
})

test_that("Block placebo rescales the controls unless told not to", {
  d <- read_test()
  d <- d[d$time <= 45, ]
  att <- function(...) GeoLift(
    data = d, locations = "chicago", treatment_start_time = 36, treatment_end_time = 45, ns = 10,
    ...
  )$inference$ATT
  scaled <- att(scale_controls = TRUE)
  expect_equal(att(method = "block_placebo", ConfidenceIntervals = TRUE), scaled)
  expect_equal(att(), att(scale_controls = FALSE))
  expect_false(isTRUE(all.equal(att(), scaled)))
})

test_that("One-sided block placebo has one end and half the p-value", {
  d <- read_test()
  d <- d[d$time <= 45, ]
  run <- function(stat_test, alpha) {
    inference <- GeoLift(
      data = d, locations = c("chicago", "portland"), treatment_start_time = 36,
      treatment_end_time = 45, alpha = alpha, ns = 10, stat_test = stat_test,
      ConfidenceIntervals = TRUE, method = "block_placebo"
    )$inference
    c(inference$Lower.Conf.Int, inference$Upper.Conf.Int, inference$pvalue, inference$ATT)
  }
  two_sided <- run("Total", 0.1)
  positive <- run("Positive", 0.05)
  negative <- run("Negative", 0.05)
  expect_equal(positive[1:2], c(two_sided[1], Inf))
  expect_equal(negative[1:2], c(-Inf, two_sided[2]))
  # The estimate is negative here
  expect_lt(two_sided[4], 0)
  expect_equal(negative[3], two_sided[3] / 2)
  expect_equal(positive[3], 1 - two_sided[3] / 2)
})

test_that("Block placebo refuses what it can't do", {
  d <- read_test()
  run <- function(start, ...) GeoLift(
    data = d, locations = "chicago", treatment_start_time = start, treatment_end_time = 105,
    ConfidenceIntervals = TRUE, method = "block_placebo", ...
  )
  expect_error(run(30), "twice as long")
  expect_error(
    MultiCellWinner(structure(list(), class = "MultiCellPower"), method = "block_placebo", stat_test = "Positive"),
    "no winner"
  )
})

test_that("Multi-cell tests accept block placebo", {
  d <- read_test()
  d <- d[d$time <= 40, ]
  out <- capture.output(cells <- suppressMessages(GeoLiftMultiCell(
    data = d, locations = list(cell_1 = list("chicago"), cell_2 = list("portland")),
    treatment_start_time = 31, treatment_end_time = 40, ns = 10, method = "block_placebo"
  )))
  expect_length(cells$results[[1]]$block_placebo$daily_errors, 30)
})

test_that("DailyConfidenceIntervals = FALSE drops only the daily intervals", {
  d <- read_test()
  d <- d[d$time <= 45, ]
  run <- function(...) suppressMessages(GeoLift(
    data = d, locations = c("chicago", "portland"), treatment_start_time = 36,
    treatment_end_time = 45, conformal_type = "block", grid_size = 20,
    scale_controls = FALSE, ...
  ))
  days <- 36:45
  for (method in c("conformal", "jackknife+", "block_placebo")) {
    daily <- run(ConfidenceIntervals = TRUE, method = method)
    average <- run(ConfidenceIntervals = TRUE, method = method, DailyConfidenceIntervals = FALSE)
    expect_equal(average$inference, daily$inference)
    expect_equal(average$summary$average_att, daily$summary$average_att)
    expect_equal(average$summary$att$Estimate, daily$summary$att$Estimate)
    expect_false(anyNA(daily$summary$att[days, c("lower_bound", "upper_bound", "p_val")]))
    expect_true(all(is.na(average$summary$att[, c("lower_bound", "upper_bound", "p_val")])))
  }
  no_interval <- run(DailyConfidenceIntervals = FALSE)
  expect_equal(no_interval$inference$pvalue, daily$summary$average_att$p_val)
  expect_no_error(suppressMessages(print(summary(average))))
  for (type in c("Lift", "ATT", "Incrementality")) {
    pdf(NULL)
    expect_no_warning(suppressMessages(print(plot(average, type = type))))
    dev.off()
  }
})

test_that("GeoLiftMultiCell() passes DailyConfidenceIntervals on", {
  d <- read_test()
  d <- d[d$time <= 40, ]
  capture.output(cells <- suppressMessages(GeoLiftMultiCell(
    data = d, locations = list(cell_1 = list("chicago"), cell_2 = list("portland")),
    treatment_start_time = 31, treatment_end_time = 40, ns = 10, grid_size = 10,
    DailyConfidenceIntervals = FALSE
  )))
  for (cell in cells$results) expect_true(all(is.na(cell$summary$att$lower_bound)))
})

test_that("scale_controls = TRUE equals rescaling the controls by hand", {
  d <- read_test()
  d <- d[d$time <= 45, ]
  locations <- c("chicago", "portland")
  means <- tapply(d$Y[d$time < 36], d$location[d$time < 36], mean)
  factors <- mean(means[locations]) / means
  factors[locations] <- 1
  by_hand <- d
  by_hand$Y <- d$Y * as.vector(factors[d$location])
  run <- function(data, ...) suppressMessages(GeoLift(
    data = data, locations = locations, treatment_start_time = 36, treatment_end_time = 45,
    conformal_type = "block", grid_size = 20, ConfidenceIntervals = TRUE, ...
  ))
  for (method in c("conformal", "jackknife+", "block_placebo")) {
    scaled <- run(d, model = "Ridge", method = method, scale_controls = TRUE)
    expected <- run(by_hand, model = "Ridge", method = method, scale_controls = FALSE)
    expect_equal(scaled$inference, expected$inference)
    expect_equal(scaled$y_hat, expected$y_hat)
    expect_equal(scaled$df_weights$weight, expected$df_weights$weight)
  }
  expect_equal(scaled$df_weights$scale, as.vector(factors[scaled$df_weights$location]))
  # The returned data keep their units, and the default changes nothing
  off <- run(d, model = "Ridge", method = "block_placebo", scale_controls = FALSE)
  expect_equal(scaled$data, off$data)
  expect_named(off$df_weights, c("location", "weight"))
  expect_false(isTRUE(all.equal(scaled$inference$ATT, off$inference$ATT)))
  expect_no_error(suppressMessages(print(summary(scaled))))
  best <- run(d, model = "best", scale_controls = TRUE)
  expect_equal(best$inference, run(by_hand, model = "best")$inference)
})

test_that("scale_controls = TRUE removes the bias from shared growth", {
  # Same percentage growth everywhere, and a test market larger than any control
  size <- c(500, 100, 150, 200, 120)
  d <- expand.grid(time = 1:40, location = letters[1:5], stringsAsFactors = FALSE)
  d$Y <- size[match(d$location, letters)] * (1 + 0.01 * d$time)
  att <- function(...) GeoLift(
    data = d, locations = "a", treatment_start_time = 31, treatment_end_time = 40, ns = 10, ...
  )$inference$ATT
  expect_gt(att(), 10)
  expect_equal(att(scale_controls = TRUE), 0, tolerance = 1e-6)
})

test_that("scale_controls = TRUE refuses markets without a positive average", {
  d <- read_test()
  d$Y[d$location == "atlanta"] <- 0
  expect_error(
    GeoLift(data = d, locations = "chicago", treatment_start_time = 91,
      treatment_end_time = 105, scale_controls = TRUE),
    "Not so in: atlanta"
  )
})

test_that("GeoLiftMultiCell() passes scale_controls on", {
  d <- read_test()
  d <- d[d$time <= 40, ]
  capture.output(cells <- suppressMessages(GeoLiftMultiCell(
    data = d, locations = list(cell_1 = list("chicago"), cell_2 = list("portland")),
    treatment_start_time = 31, treatment_end_time = 40, ns = 10, grid_size = 10,
    scale_controls = TRUE
  )))
  for (cell in cells$results) expect_true(all(cell$df_weights$scale > 0))
})

test_that("synth_qp_matrices() gives OSQP the same input as binding the blocks", {
  by_blocks <- function(X0, V) {
    n0 <- nrow(X0)
    t0 <- ncol(X0)
    P <- Matrix::bdiag(Matrix::Matrix(0, n0, n0, sparse = TRUE), V)
    A <- Matrix::rbind2(
      Matrix::rbind2(
        Matrix::Matrix(c(rep(1, n0), rep(0, t0)), nrow = 1, sparse = TRUE),
        Matrix::cbind2(Matrix::Diagonal(n0), Matrix::Matrix(0, n0, t0, sparse = TRUE))
      ),
      Matrix::cbind2(-t(X0), Matrix::Diagonal(t0))
    )
    # The conversions that osqp::osqp() makes
    list(
      P = Matrix::triu(as(as(as(P, "CsparseMatrix"), "generalMatrix"), "dMatrix")),
      A = as(as(as(A, "CsparseMatrix"), "generalMatrix"), "dMatrix")
    )
  }
  expect_same <- function(X0, V) {
    new <- synth_qp_matrices(X0, V)
    old <- by_blocks(X0, V)
    for (m in c("P", "A")) {
      expect_true(methods::validObject(new[[m]]))
      expect_s4_class(new[[m]], class(old[[m]]))
      for (s in c("i", "p", "x", "Dim")) {
        expect_identical(methods::slot(new[[m]], s), methods::slot(old[[m]], s))
      }
    }
  }
  set.seed(1)
  X0 <- matrix(rnorm(60), 12, 5, dimnames = list(letters[1:12], 1:5))
  expect_same(X0, diag(5))
  expect_same(X0, crossprod(matrix(rnorm(25), 5)))
  X0[3, 2] <- 0
  X0[7, ] <- 0
  expect_same(X0, diag(c(1, 0, 2, 0.5, 3)))
  expect_same(X0[1, , drop = FALSE], diag(5))
  expect_same(X0[, 1, drop = FALSE], diag(1))
})

test_that("the fast block placebo refits match the package's own fit", {
  d <- read_test()
  fit <- function(controls, days) {
    x <- d[d$location %in% c("chicago", "portland", controls) & d$time <= days, ]
    x$D <- as.integer(x$location %in% c("chicago", "portland") & x$time > days - 5)
    suppressMessages(augsynth(Y ~ D,
      unit = location, time = time, data = x, t_int = days - 4,
      progfunc = "Ridge", scm = TRUE, fixedeff = TRUE
    ))
  }
  others <- setdiff(unique(d$location), c("chicago", "portland"))
  # Fewer and more controls than days, and only two
  for (case in list(list(others[1:8], 45), list(others[1:2], 35), list(others, 35))) {
    ascm <- fit(case[[1]], case[[2]])
    wide <- ascm$data
    fast <- ridge_block_errors(
      wide$X[wide$trt == 0, , drop = FALSE],
      colMeans(wide$X[wide$trt == 1, , drop = FALSE]), 5
    )
    expect_equal(fast, refit_block_errors(ascm, 5), tolerance = 1e-5)
  }
})
