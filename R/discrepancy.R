# If S = U'U and Omega = V'V, tr(S Omega^-1) = ||U V^-1||_F^2.
# Combine the diagonal terms before summing to avoid cancellation near S = Omega.
ml_discrepancy <- function(U, V) {
  A <- forwardsolve(t(V), t(U))
  d <- diag(A)
  delta <- d - 1
  log_d <- log(d)
  near <- abs(delta) < .5
  log_d[near] <- log1p(delta[near])
  sum(A[lower.tri(A)]^2) + sum(delta^2 + 2 * (delta - log_d))
}

fit_values <- function(U, V, df, variances = 1) {
  f <- ml_discrepancy(U, V)
  baseline <- sum(log(variances)) - 2 * sum(log(diag(U)))
  list(discrepancy = f, rmsea = sqrt(f / df),
       cfi = if (baseline > 0) 1 - f / baseline else NA_real_)
}

fixed_values <- function(Sigma, Omega, df) {
  U <- check_matrix(Sigma, "Sigma")
  V <- check_matrix(Omega, "Omega")
  if (nrow(U) != nrow(V)) stop("Sigma and Omega must have the same dimensions.")
  fit_values(U, V, df, diag(Sigma))
}
