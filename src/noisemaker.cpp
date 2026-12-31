// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

// Use Rcpp::stop() for errors in this file. Rf_error() skips C++ destructors
// and leaks every live matrix.

// R CMD check requires this setting. Rcpp does not generate it.
// [[Rcpp::init]]
void force_symbols(DllInfo* dll) { R_forceSymbols(dll, TRUE); }

// Solve V'X = B for an upper triangular V.
static arma::mat solve_transposed(const arma::mat& V, const arma::mat& B) {
  return arma::solve(arma::trimatl(V.t()), B,
                     arma::solve_opts::fast + arma::solve_opts::no_approx);
}

// If S = U'U and Omega = V'V, tr(S Omega^-1) = ||U V^-1||_F^2.
// Combine the diagonal terms before summing to avoid cancellation near
// S = Omega.
// [[Rcpp::export(rng = false)]]
double ml_discrepancy(const arma::mat& U, const arma::mat& V) {
  const arma::mat A = solve_transposed(V, U.t());
  double total = 0.0;
  for (arma::uword j = 0; j < A.n_cols; ++j) {
    const double delta = A(j, j) - 1.0;
    total += delta * delta + 2.0 * (delta - std::log(A(j, j)));
    for (arma::uword i = j + 1; i < A.n_rows; ++i) total += A(i, j) * A(i, j);
  }
  return total;
}

// Scale the provisional minor loadings W and add them to Rpop. Returns the
// scaled W, the correlation matrix S and its Cholesky factor U. Returns the
// reason as a string if the candidate is not usable.
// [[Rcpp::export(rng = false)]]
SEXP tkl_candidate(double v, double eps, const arma::mat& Rpop, arma::mat W,
                   const arma::vec& u) {
  for (arma::uword j = 0; j < W.n_cols; ++j) {
    W.col(j) *= std::pow(1.0 - eps, static_cast<double>(j));
  }
  const arma::vec ss = arma::sum(arma::square(W), 1);
  if (arma::any(ss == 0.0)) return Rcpp::wrap("Cannot scale a zero row in W.");
  W.each_col() %= arma::sqrt(v * u / ss);

  arma::mat S = Rpop + W * W.t();
  S.diag().ones();
  arma::mat U;
  if (!arma::chol(U, S) || U.diag().min() < 1e-7) {
    return Rcpp::wrap("Candidate is singular or ill-conditioned.");
  }
  return Rcpp::List::create(Rcpp::_["W"] = W, Rcpp::_["S"] = S,
                            Rcpp::_["U"] = U);
}

// The ML discrepancy is strictly convex in S. To extremize tr(P S) on
// F(S) <= f, diag(S) = 1, the Lagrange equations give
// S^-1 = P + t P + diag(d). Positive t minimizes the trace (max CFI).
// For fixed t, solve diag(S) = 1 by damped Newton on sum(d) - logdet(B),
// where B = S^-1. Its Hessian is S * S (elementwise product).
// [[Rcpp::export(rng = false)]]
arma::mat space_matrix(arma::mat B) {
  arma::mat S, C;
  for (int iter = 0; iter < 100; ++iter) {
    if (!arma::inv_sympd(S, B))
      Rcpp::stop("The precision matrix is not positive definite.");
    const arma::vec g = S.diag() - 1.0;
    if (arma::abs(g).max() < 1e-11) return B;
    C = arma::chol(S % S);
    const arma::vec half = solve_transposed(C, g);
    const arma::vec step =
        arma::solve(arma::trimatu(C), half,
                    arma::solve_opts::fast + arma::solve_opts::no_approx);
    // Bound the step in the local Hessian norm to preserve definiteness.
    B.diag() += step / (1.0 + arma::norm(half));
  }
  Rcpp::stop(
      "Could not resolve the fit-space boundary at this model and RMSEA.");
}

// Bartlett A'A ~ W(m, I). If V'V = Omega, the covariance draw is
// m V' A^-1 A^-T V. Fractional degrees of freedom are intentional.
// The order of the random draws is fixed so that seeds stay reproducible.
// [[Rcpp::export]]
arma::mat iw_draw(const arma::mat& V, double m) {
  const arma::uword p = V.n_rows;
  arma::mat At(p, p, arma::fill::zeros);
  for (arma::uword i = 0; i < p; ++i) At(i, i) = std::sqrt(R::rchisq(m - i));
  for (arma::uword j = 0; j < p; ++j) {
    for (arma::uword i = j + 1; i < p; ++i) At(j, i) = R::norm_rand();
  }
  const arma::mat X = solve_transposed(At, V);
  return m * (X.t() * X);
}
