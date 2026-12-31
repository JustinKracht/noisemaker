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
#' @param mod An [fa_model()] or `fungible::simFA()` model object.
#' @param target_rmsea (scalar) Target RMSEA value.
#' @return A population correlation matrix with the dimensions of the model.
#' @export
#' @references Cudeck, R., & Browne, M. W. (1992). Constructing a covariance
#'   matrix that yields a specified minimizer and a specified minimum
#'   discrepancy function value. *Psychometrika*, *57*(3), 357–369.
#'   <https://doi.org/10.1007/BF02295424>
#' @examples
#' Lambda <- kronecker(diag(3), matrix(.6, 5, 1))
#' Phi <- matrix(.3, 3, 3)
#' diag(Phi) <- 1
#' mod <- fa_model(Lambda, Phi)
#' Sigma <- cb(mod, target_rmsea = .05)
#' rmsea(Sigma, mod$Rpop, k = 3)

cb <- function(mod, target_rmsea, fit = "fixed") {
  check_fit(fit)
  check_number(target_rmsea, "target_rmsea", 0, 1)
  mod <- check_model(mod)
  O <- mod$Rpop
  df <- efa_df(nrow(O), ncol(mod$loadings))
  if (target_rmsea == 0) {
    return(O)
  }

  projection <- cb_projection(mod, fit)
  cb_sample(mod, target_rmsea, fit, df, projection)$Sigma
}

cb_sample <- function(mod, target_rmsea, fit, df, projection) {
  scale_direction(
    mod,
    target_rmsea,
    fit,
    df,
    projection$V,
    cb_direction(projection),
    "CB"
  )
}

scale_direction <- function(mod, target_rmsea, fit, df, V, E, method) {
  # Eigenvalues of V^-T E V^-1 give both the admissible interval and
  # the exact fixed discrepancy along this ray.
  left <- forwardsolve(t(V), E)
  lambda <- eigen(
    forwardsolve(t(V), t(left)),
    symmetric = TRUE,
    only.values = TRUE
  )$values
  upper <- -(1 - 1e-12) / min(lambda)
  discrepancy <- function(kappa) {
    z <- kappa * lambda
    sum(z - log1p(z)) - df * target_rmsea^2
  }
  if (discrepancy(upper) < 0) {
    stop("Target exceeds the safe positive-definite interval.")
  }
  kappa <- stats::uniroot(discrepancy, c(0, upper), tol = 1e-13)$root
  S <- mod$Rpop + kappa * E
  diag(S) <- 1
  score <- evaluate_fit(mod, S, fit)
  actual <- score$rmsea
  if (abs(actual - target_rmsea) > 1e-6) {
    stop(
      method,
      " target missed after scoring. Requested ",
      target_rmsea,
      ", obtained ",
      actual,
      "."
    )
  }
  list(
    Sigma = S,
    rmsea = actual,
    cfi = score$cfi,
    v = NA_real_,
    eps = NA_real_,
    m = NA_real_
  )
}

# Only the final random residual varies across a batch. Keep the QR
# factorization local to the generation call and out of the result.
cb_projection <- function(mod, fit, fisher = FALSE) {
  V <- chol(mod$Rpop)
  efa <- fit == "refit"
  L <- mod$loadings
  p <- nrow(L)
  # Fisher projection uses whitened derivatives and an orthonormal
  # symmetric vectorization. Preserve the original CB coordinates otherwise.
  P <- if (fisher) forwardsolve(t(V), diag(p)) else chol2inv(V)
  PL <- P %*% L
  # Each derivative is a symmetric outer product. Weight off-diagonals
  # twice to express the trace inner product on the lower triangle.
  ix <- which(lower.tri(P, diag = TRUE), arr.ind = TRUE)
  i <- ix[, 1]
  j <- ix[, 2]
  weight <- 1 + (i != j)
  if (fisher) {
    weight <- sqrt(weight)
  }
  pairs <- which(efa | L != 0, arr.ind = TRUE)
  factors <- which(lower.tri(mod$Phi), arr.ind = TRUE)
  A <- cbind(P[, pairs[, 1], drop = FALSE], PL[, factors[, 1], drop = FALSE], P)
  B <- cbind(
    (PL %*% mod$Phi)[, pairs[, 2], drop = FALSE],
    PL[, factors[, 2], drop = FALSE],
    P / 2
  )
  jacobian <- vapply(
    seq_len(ncol(A)),
    function(h) {
      weight * (A[i, h] * B[j, h] + B[i, h] * A[j, h])
    },
    numeric(length(i))
  )
  # Rank-revealing QR removes rotational redundancy without normal equations.
  list(V = V, basis = qr(jacobian, tol = 1e-9), ix = ix, weight = weight)
}

cb_direction <- function(projection) {
  p <- nrow(projection$V)
  residual <- qr.resid(projection$basis, stats::rnorm(nrow(projection$ix)))
  E <- matrix(0, p, p)
  E[projection$ix] <- residual
  diag(E) <- 0
  E + t(E)
}
