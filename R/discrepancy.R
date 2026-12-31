fit_values <- function(U, V, df, variances = 1) {
  f <- ml_discrepancy(U, V)
  baseline <- sum(log(variances)) - 2 * sum(log(diag(U)))
  list(
    discrepancy = f,
    rmsea = sqrt(f / df),
    cfi = if (baseline > 0) 1 - f / baseline else NA_real_
  )
}

fixed_values <- function(Sigma, Omega, df) {
  U <- check_matrix(Sigma, "Sigma")
  V <- check_matrix(Omega, "Omega")
  if (nrow(U) != nrow(V)) {
    stop("Sigma and Omega must have the same dimensions.")
  }
  fit_values(U, V, df, diag(Sigma))
}
