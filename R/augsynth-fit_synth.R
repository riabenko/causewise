# This file is adapted from the augsynth package (commit 7e70072, v0.2.0),
# https://github.com/ebenmichael/augsynth
# Copyright (c) 2018 Elijahu Ben-Michael. Licensed under the MIT license; see
# inst/COPYRIGHTS for the full notice. Modified for causewise.

#######################################################
# Helper scripts to fit synthetic controls to simulations
#######################################################

# Make a V matrix from a vector (or null)
#
# @noRd
make_V_matrix <- function(t0, V) {
  if(is.null(V)) {
        V <- diag(rep(1, t0))
    } else if(is.vector(V)) {
        if(length(V) != t0) {
          stop(paste("`V` must be a vector with", t0, "elements or a", t0,
                     "x", t0, "matrix"))
        }
        V <- diag(V)
    } else if(ncol(V) == 1 & nrow(V) == t0) {
        V <- diag(c(V))
    } else if(ncol(V) == t0 & nrow(V) == 1) {
        V <- diag(c(V))
    } else if(nrow(V) == t0) {
    } else {
        stop(paste("`V` must be a vector with", t0, "elements or a", t0,
                     "x", t0, "matrix"))
    }

  return(V)
}

# Fit synthetic controls on outcomes after formatting data
# @param synth_data Panel data in format of Synth::dataprep
# @param V Matrix to scale the obejctive by
# @noRd
# @return \itemize{
#          \item{"weights"}{Synth weights}
#          \item{"l2_imbalance"}{Imbalance in pre-period outcomes, measured by the L2 norm}
#          \item{"scaled_l2_imbalance"}{L2 imbalance scaled by L2 imbalance of uniform weights}
# }
fit_synth_formatted <- function(synth_data, V = NULL) {


    t0 <- dim(synth_data$Z0)[1]
    ## if no  is supplied, set equal to 1

    V <- make_V_matrix(t0, V)

    weights <- synth_qp(synth_data$X1, t(synth_data$X0), V)
    l2_imbalance <- sqrt(sum((synth_data$Z0 %*% weights - synth_data$Z1)^2))

    ## primal objective value scaled by least squares difference for mean
    uni_w <- matrix(1/ncol(synth_data$Z0), nrow=ncol(synth_data$Z0), ncol=1)
    unif_l2_imbalance <- sqrt(sum((synth_data$Z0 %*% uni_w - synth_data$Z1)^2))
    scaled_l2_imbalance <- l2_imbalance / unif_l2_imbalance

    return(list(weights=weights,
                l2_imbalance=l2_imbalance,
                scaled_l2_imbalance=scaled_l2_imbalance))
}

# Solve the synth QP directly
#
# Introduces an auxiliary variable theta = t(X0) %*% gamma (the synthetic
# control's implied outcome path) tied to the donor weights gamma by a
# linear equality constraint, and puts the quadratic term on theta
# (t0 x t0) instead of gamma (n0 x n0). This avoids ever forming the dense
# n0 x n0 donor Gram matrix X0 %*% V %*% t(X0), which is the memory/time
# bottleneck for large donor pools; solutions are algebraically identical
# to the direct Gram-matrix formulation, up to solver tolerance. Mirrors
# the auxiliary-variable pattern already used in multisynth_qp()
# (make_constraint_mats()/make_Pmat() in multi_synth_qp.R), adapted to
# this function's V convention (V is used directly, not squared).
# @param X1 Target vector
# @param X0 Matrix of control outcomes
# @param V Scaling matrix
# @noRd
synth_qp <- function(X1, X0, V) {

    n0 <- nrow(X0)
    t0 <- ncol(X0)

    ## variables are z = [gamma (n0); theta (t0)]
    mats <- synth_qp_matrices(X0, V)
    qvec <- c(numeric(n0), - t(V) %*% X1)

    l <- c(1, numeric(n0), numeric(t0))
    u <- c(1, rep(1, n0), numeric(t0))

    settings = osqp::osqpSettings(verbose = FALSE,
                                  eps_rel = 1e-8,
                                  eps_abs = 1e-8)
    sol <- osqp::solve_osqp(P = mats$P, q = qvec,
                            A = mats$A, l = l, u = u,
                            pars = settings)

    return(sol$x[1:n0])
}

# Matrices of the synth QP, in the compressed sparse column form that OSQP takes
#
# Writing the slots directly is much faster than binding blocks with the Matrix
# package, and synth_qp() runs thousands of times per block placebo interval.
# Exact zeros are left out, as Matrix does, so OSQP gets the same input.
# P is the upper triangle of
#   [0  0]
#   [0  V]
# and A has the rows
#   [1' 0]        sum-to-one on gamma
#   [I  0]        box constraint 0 <= gamma <= 1
#   [-t(X0)  I]   theta = t(X0) %*% gamma; X0 is n0 x t0, so its block is -t(X0)
# @param X0 Matrix of control outcomes
# @param V Scaling matrix
# @noRd
synth_qp_matrices <- function(X0, V) {

    n0 <- nrow(X0)
    t0 <- ncol(X0)
    stored <- function(x) is.na(x) | x != 0

    keep <- stored(V) & row(V) <= col(V)
    P <- methods::new("dtCMatrix",
                      i = n0 + row(V)[keep] - 1L,
                      p = c(integer(n0 + 1), as.integer(cumsum(colSums(keep)))),
                      x = as.numeric(V[keep]),
                      Dim = c(n0 + t0, n0 + t0),
                      uplo = "U", diag = "N")

    ## one column per control: its 1 in the sum, its 1 in the box, its outcomes
    x <- rbind(1, 1, -unname(t(X0)))
    i <- rbind(0L, seq_len(n0), matrix(n0 + seq_len(t0), t0, n0))
    keep <- stored(x)
    n_stored <- c(colSums(keep), rep(1, t0))
    A <- methods::new("dgCMatrix",
                      i = c(i[keep], n0 + seq_len(t0)),
                      p = c(0L, as.integer(cumsum(n_stored))),
                      x = c(x[keep], rep(1, t0)),
                      Dim = c(1L + n0 + t0, n0 + t0))

    return(list(P = P, A = A))
}
