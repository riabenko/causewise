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

test_that("Block placebo matches separate fits with each stretch held out", {
  d <- read_test()
  d <- d[d$time <= 45, ]
  locations <- c("chicago", "portland")
  start <- 36
  test_length <- 10
  for (model in c("none", "Ridge")) {
    g <- GeoLift(
      data = d, locations = locations, treatment_start_time = start,
      treatment_end_time = 45, model = model, alpha = 0.1, ns = 10,
      ConfidenceIntervals = TRUE, method = "block_placebo"
    )
    effects <- sapply(1:(start - test_length), function(first) {
      pre <- d[d$time < start, ]
      held_out <- first:(first + test_length - 1)
      pre$time <- match(pre$time, c(setdiff(1:(start - 1), held_out), held_out))
      fit <- ASCMExecution(
        data = pre, treatment_locations = locations, model = model,
        treatment_start_time = start - test_length, treatment_end_time = start - 1
      )$augsynth_model
      mean(predict(fit, att = TRUE)[(start - test_length):(start - 1)])
    })
    rms <- sqrt(mean(effects^2))
    att <- g$inference$ATT
    expect_equal(g$block_placebo$placebo_effects, effects, tolerance = 1e-6)
    expect_equal(g$block_placebo$df, 2)
    expect_equal(
      c(g$inference$Lower.Conf.Int, g$inference$Upper.Conf.Int),
      att + c(-1, 1) * qt(0.95, 2) * rms, tolerance = 1e-6
    )
    expect_equal(g$inference$pvalue, 2 * pt(-abs(att) / rms, 2), tolerance = 1e-6)
    expect_equal(g$upper_bound, g$inference$Upper.Conf.Int * test_length * 2)
    expect_no_error(suppressMessages(print(summary(g))))
  }
  expect_equal(
    ConfIntervals(g$results, 36, 45, alpha = 0.1, stat_func = NULL, method = "block_placebo",
      grid_size = NULL, conformal_type = NULL, ns = NULL),
    c(g$inference$Lower.Conf.Int, g$inference$Upper.Conf.Int)
  )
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
  expect_error(run(75), "at least 3 times as long")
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
  expect_length(cells$results[[1]]$block_placebo$placebo_effects, 21)
})

test_that("DailyConfidenceIntervals = FALSE drops only the daily intervals", {
  d <- read_test()
  d <- d[d$time <= 45, ]
  run <- function(...) suppressMessages(GeoLift(
    data = d, locations = c("chicago", "portland"), treatment_start_time = 36,
    treatment_end_time = 45, conformal_type = "block", grid_size = 20, ...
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
    expected <- run(by_hand, model = "Ridge", method = method)
    expect_equal(scaled$inference, expected$inference)
    expect_equal(scaled$y_hat, expected$y_hat)
    expect_equal(scaled$df_weights$weight, expected$df_weights$weight)
  }
  expect_equal(scaled$df_weights$scale, as.vector(factors[scaled$df_weights$location]))
  # The returned data keep their units, and the default changes nothing
  off <- run(d, model = "Ridge", method = "block_placebo")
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
