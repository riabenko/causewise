// Local addition to causewise (not in the official package).
//
// Daily errors of the ridge-augmented synthetic control on held-out blocks of
// pre-treatment days, for method = "block_placebo". Same model as
// fit_augsynth_internal() with progfunc = "ridge", scm = TRUE, fixedeff = TRUE
// and no covariates, ~100 times faster: the simplex QP is solved exactly
// (active set) instead of with OSQP, and the ridge penalty search uses one
// eigendecomposition per fit. Any error here makes block_placebo_errors() use
// fit_augsynth_internal() instead.
#include <RcppArmadillo.h>
using namespace arma;

// min 0.5 w'Gw - c'w, sum(w) = 1, w >= 0. w holds a feasible start.
static void simplex_qp(const mat& G, const vec& c, vec& w) {
  const uword n = G.n_rows;
  std::vector<bool> in(n);
  for (uword i = 0; i < n; i++) in[i] = w[i] > 0;
  const double tol = 1e-11 * (max(abs(G.diag())) + max(abs(c)));
  for (int iter = 0; iter < 500; iter++) {
    // equality-constrained solution on the support, stepping back at a bound
    for (;;) {
      std::vector<uword> p; for (uword i = 0; i < n; i++) if (in[i]) p.push_back(i);
      uvec P(p); uword m = P.n_elem;
      mat K(m + 1, m + 1, fill::ones); K(m, m) = 0; K.submat(0, 0, m - 1, m - 1) = G.submat(P, P);
      double sc = mean(G.diag()); K.row(m) *= sc; K.col(m) *= sc; K(m, m) = 0;
      vec r(m + 1); r.head(m) = c.elem(P); r[m] = sc;
      vec z; if (!solve(z, K, r, solve_opts::fast)) Rcpp::stop("singular QP");
      double step = 1; int drop = -1;
      for (uword k = 0; k < m; k++) if (z[k] <= 0) {
        double s = w[P[k]] / (w[P[k]] - z[k]);
        if (s < step || drop < 0) { step = std::min(step, s); drop = k; }
      }
      for (uword k = 0; k < m; k++) w[P[k]] += step * (z[k] - w[P[k]]);
      if (drop < 0) break;
      w[P[drop]] = 0; in[P[drop]] = false;
    }
    vec g = G * w - c; double nu = 0; uword m = 0;
    for (uword i = 0; i < n; i++) if (in[i]) { nu += g[i]; m++; }
    nu /= m;
    int add = -1; double worst = -tol;
    for (uword i = 0; i < n; i++) if (!in[i] && g[i] - nu < worst) { worst = g[i] - nu; add = i; }
    if (add < 0) {
      // On the support the gradient must be constant, or the solve was inexact
      for (uword i = 0; i < n; i++) if (in[i] && !(std::abs(g[i] - nu) < 1e5 * tol)) Rcpp::stop("inexact QP");
      return;
    }
    in[add] = true;
  }
  Rcpp::stop("QP did not converge");
}

// C: controls x days, y: treated average per day; train/test: 0-based days.
// Returns the daily errors (actual minus forecast) on the test days.
static vec fit_errors(const mat& C, const rowvec& y, const uvec& train, const uvec& test) {
  mat Xc = C.cols(train); rowvec x1 = y.elem(train).t();
  vec mc = mean(Xc, 1); double m1 = mean(x1);
  Xc.each_col() -= mc; x1 -= m1;
  mat Ct = C.cols(test); Ct.each_col() -= mc; rowvec yt = y.elem(test).t() - m1;
  rowvec cm = mean(Xc, 0); Xc.each_row() -= cm; x1 -= cm;
  const uword n = Xc.n_rows, T = Xc.n_cols;
  mat G = Xc * Xc.t(); vec c = Xc * x1.t();
  vec syn(n, fill::zeros); { vec d = 0.5 * G.diag() - c; syn[d.index_min()] = 1; }
  simplex_qp(G, c, syn);
  vec ev; mat Q; eig_sym(ev, Q, G);
  const int L = 21; vec lam(L);
  for (int j = 0; j < L; j++) lam[j] = ev.max() * std::pow(std::pow(1e-8, 1.0 / 20), j);
  mat err(T - 1, L);
  for (uword i = 0; i + 1 < T; i++) {
    vec x = Xc.col(i); mat Gi = G - x * x.t(); vec ci = c - x * x1[i];
    vec s = syn; simplex_qp(Gi, ci, s);
    vec a = Q.t() * x, b = Q.t() * (ci - Gi * s); double e0 = x1[i] - dot(x, s);
    for (int j = 0; j < L; j++) {
      vec q = a / (ev + lam[j]);
      double e = e0 - dot(q, b) / (1 - dot(q, a));
      err(i, j) = e * e;
    }
  }
  rowvec me = mean(err, 0), se = stddev(err, 0, 0) / std::sqrt((double)(T - 1));
  uword k = me.index_min(); double lim = me[k] + se[k], best = 0;
  for (int j = 0; j < L; j++) if (me[j] <= lim) best = std::max(best, lam[j]);
  vec w = syn + Q * ((Q.t() * (c - G * syn)) / (ev + best));
  return (yt - w.t() * Ct).t();
}

// C: controls x pre-treatment days, y: treated average per day, len: block length.
// One row per block (first day 1, 2, ...), one column per day of the block.
// [[Rcpp::export]]
arma::mat ridge_block_errors(const arma::mat& C, const arma::rowvec& y, int len) {
  const int t0 = y.n_elem, B = t0 - len + 1;
  uvec days = regspace<uvec>(0, t0 - 1); mat E(B, len);
  for (int b = 0; b < B; b++) {
    uvec train(t0 - len); uword k = 0;
    for (int t = 0; t < t0; t++) if (t < b || t >= b + len) train[k++] = t;
    E.row(b) = fit_errors(C, y, train, days.subvec(b, b + len - 1)).t();
  }
  return E;
}
