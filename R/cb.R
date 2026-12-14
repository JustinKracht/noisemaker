#' Cudeck & Browne (1992) model error method
#'
#' Generate a population correlation matrix using the model described in Cudeck
#' and Browne (1992). Analytic derivatives define the ML stationary
#' directions. An eigenvalue bound keeps the result positive definite.
#' @param fit The default `"fixed"` uses the nonzero loading pattern and
#'   legacy EFA degrees of freedom. `"refit"` projects against all EFA
#'   loading directions and checks the achieved RMSEA by ML refitting.
#'   Stationarity alone cannot guarantee a global minimum.
#'
#' @param mod A `fungible::simFA()` model object.
#' @param target_rmsea (scalar) Target RMSEA value.
#' @export
#' @references Cudeck, R., & Browne, M. W. (1992). Constructing a covariance
#'   matrix that yields a specified minimizer and a specified minimum
#'   discrepancy function value. *Psychometrika*, *57*(3), 357–369.
#'   <https://doi.org/10/cq6ckd>

cb <- function(mod, target_rmsea, fit = "fixed") {
  check_fit(fit)
  check_number(target_rmsea, "target_rmsea", 0, 1)
  mod <- check_model(mod)
  O <- mod$Rpop
  df <- efa_df(nrow(O), ncol(mod$loadings))
  if (target_rmsea == 0) return(O)

  V <- chol(O)
  E <- cb_direction(mod, V, fit == "refit")
  # Eigenvalues of V^-T E V^-1 give both the admissible interval and
  # the exact fixed discrepancy along this ray.
  left <- forwardsolve(t(V), E)
  lambda <- eigen(forwardsolve(t(V), t(left)), symmetric = TRUE,
                  only.values = TRUE)$values
  upper <- -(1 - 1e-12) / min(lambda)
  discrepancy <- function(kappa) {
    z <- kappa * lambda
    sum(z - log1p(z)) - df * target_rmsea^2
  }
  if (discrepancy(upper) < 0) stop("Target exceeds the safe positive-definite interval.")
  kappa <- stats::uniroot(discrepancy, c(0, upper), tol = 1e-13)$root
  S <- O + kappa * E
  diag(S) <- 1
  actual <- evaluate_fit(mod, S, fit)$rmsea
  if (abs(actual - target_rmsea) > 1e-6) {
    stop("CB target missed after scoring. Requested ", target_rmsea, ", obtained ", actual, ".")
  }
  S
}

cb_direction <- function(mod, V, efa) {
  L <- mod$loadings
  p <- nrow(L)
  k <- ncol(L)
  P <- chol2inv(V)
  PL <- P %*% L
  # Each derivative is a symmetric outer product. Weight off-diagonals
  # twice to express the trace inner product on the lower triangle.
  ix <- which(lower.tri(P, diag = TRUE), arr.ind = TRUE)
  i <- ix[, 1]
  j <- ix[, 2]
  weight <- 1 + (i != j)
  pairs <- which(efa | L != 0, arr.ind = TRUE)
  factors <- which(lower.tri(mod$Phi), arr.ind = TRUE)
  A <- cbind(P[, pairs[, 1], drop = FALSE], PL[, factors[, 1], drop = FALSE], P)
  B <- cbind((PL %*% mod$Phi)[, pairs[, 2], drop = FALSE],
             PL[, factors[, 2], drop = FALSE], P / 2)
  jacobian <- vapply(seq_len(ncol(A)), function(h) {
    weight * (A[i, h] * B[j, h] + B[i, h] * A[j, h])
  }, numeric(length(i)))
  # Rank-revealing QR removes rotational redundancy without normal equations.
  basis <- qr(jacobian, tol = 1e-9)
  residual <- qr.resid(basis, stats::rnorm(length(i)))
  E <- matrix(0, p, p)
  E[ix] <- residual
  diag(E) <- 0
  E + t(E)
}
