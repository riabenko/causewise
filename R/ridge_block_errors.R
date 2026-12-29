# Local addition to causewise (not in the official package).
#
# Daily errors of the ridge-augmented synthetic control on held-out blocks of
# pre-treatment days, for method = "block_placebo". Same model as
# fit_augsynth_internal() with progfunc = "ridge", scm = TRUE, fixedeff = TRUE
# and no covariates, but much faster: the weights are solved exactly (active
# set) instead of with OSQP, the leave-one-day-out weights for all days at once
# where the set of controls in use stays the same, and the ridge penalty search
# uses one eigendecomposition per fit. Any error here makes
# block_placebo_errors() use fit_augsynth_internal() instead.

# min 0.5 w'Gw - c'w, sum(w) = 1, w >= 0, by active set from a feasible w
simplex_qp <- function(G, c, w) {
  d <- diag(G)
  tol <- 1e-11 * (max(abs(d)) + max(abs(c)))
  sc <- mean(d)
  P <- which(w > 0)
  for (iter in 1:500) {
    repeat {
      m <- length(P)
      K <- matrix(sc, m + 1, m + 1)
      K[1:m, 1:m] <- G[P, P]
      K[m + 1, m + 1] <- 0
      z <- solve.default(K, c(c[P], sc))[1:m]
      if (all(z > 0)) {
        w[P] <- z
        break
      }
      # Step back to the first bound and drop that control
      wp <- w[P]
      s <- ifelse(z <= 0, wp / (wp - z), Inf)
      k <- which.min(s)
      w[P] <- wp + min(1, s[k]) * (z - wp)
      w[P[k]] <- 0
      P <- P[-k]
    }
    g <- drop(G[, P, drop = FALSE] %*% w[P]) - c
    nu <- mean(g[P])
    out <- g - nu
    if (max(abs(out[P])) >= 1e5 * tol) stop("inexact QP")
    out[P] <- 0
    k <- which.min(out)
    if (out[k] >= -tol) return(w)
    P <- c(P, k)
  }
  stop("QP did not converge")
}

# Daily errors (actual minus forecast) on the test days of one fit.
# C: controls x days, y: treated average per day; train/test: days
ridge_fit_errors <- function(C, y, train, test) {
  X <- C[, train, drop = FALSE]
  x1 <- y[train]
  mc <- rowMeans(X)
  m1 <- mean(x1)
  X <- X - mc
  x1 <- x1 - m1
  cm <- colMeans(X)
  X <- X - rep(cm, each = nrow(X))
  x1 <- x1 - cm
  n <- nrow(X)
  days <- seq_len(ncol(X) - 1)
  G <- tcrossprod(X)
  c <- drop(X %*% x1)
  dG <- diag(G)
  start <- numeric(n)
  start[which.min(0.5 * dG - c)] <- 1
  syn <- simplex_qp(G, c, start)

  # Weights without day i, if the same controls P stay in use (a rank-one change
  # of the equations for syn): one column per day
  P <- which(syn > 0)
  m <- length(P)
  sc <- mean(dG)
  K <- matrix(sc, m + 1, m + 1)
  K[1:m, 1:m] <- G[P, P]
  K[m + 1, m + 1] <- 0
  Xd <- X[, days, drop = FALSE]
  XP <- Xd[P, , drop = FALSE]
  V <- solve.default(K, rbind(XP, 0))[1:m, , drop = FALSE]
  resid <- x1[days] - drop(syn[P] %*% XP)
  shift <- resid / (1 - colSums(XP * V))
  S <- matrix(0, n, length(days))
  S[P, ] <- syn[P] - V * rep(shift, each = m)
  e0 <- x1[days] - colSums(XP * S[P, , drop = FALSE])
  R <- c - G[, P, drop = FALSE] %*% S[P, , drop = FALSE]   # c - G s, per day
  # Still optimal? No negative weight, and no unused control that would help
  slack <- Xd * rep(e0, each = n) - R
  slack <- slack - rep(colMeans(slack[P, , drop = FALSE]), each = n)
  tol <- 1e-11 * (max(dG) + max(abs(c)))
  ok <- colSums(S < 0) == 0
  if (m < n) ok <- ok & colSums(slack[-P, , drop = FALSE] < -tol) == 0
  for (i in which(!ok)) {
    x <- Xd[, i]
    s <- simplex_qp(G - tcrossprod(x), c - x * x1[i], syn)
    S[, i] <- s
    e0[i] <- x1[i] - sum(x * s)
    R[, i] <- c - drop(G %*% s)
  }

  # Ridge penalty: squared leave-one-day-out errors, days x penalties
  eig <- eigen(G, symmetric = TRUE)
  ev <- eig$values
  Q <- eig$vectors
  lam <- max(ev) * (1e-8^(1 / 20))^(0:20)
  shrink <- 1 / outer(ev, lam, "+")
  A <- crossprod(Q, Xd)
  B <- crossprod(Q, R) - A * rep(e0, each = n)
  err <- (e0 - crossprod(A * B, shrink) / (1 - crossprod(A * A, shrink)))^2
  me <- colMeans(err)
  se <- sqrt(colSums((err - rep(me, each = nrow(err)))^2) / (nrow(err) - 1) / nrow(err))
  k <- which.min(me)
  best <- max(lam[me <= me[k] + se[k]])
  w <- syn + drop(Q %*% (crossprod(Q, c - G %*% syn) / (ev + best)))
  Ct <- C[, test, drop = FALSE] - mc
  y[test] - m1 - drop(w %*% Ct)
}

# C: controls x pre-treatment days, y: treated average per day, len: block length.
# One row per block (first day 1, 2, ...), one column per day of the block.
ridge_block_errors <- function(C, y, len) {
  t0 <- length(y)
  C <- unname(C)
  y <- unname(y)
  t(vapply(seq_len(t0 - len + 1), function(b) {
    test <- b:(b + len - 1)
    ridge_fit_errors(C, y, seq_len(t0)[-test], test)
  }, numeric(len)))
}
