#' Specify a constrained population CFA for projected TKL
#'
#' @param syntax Single-group continuous covariance model in lavaan CFA syntax.
#' @param population Named population correlation matrix reproduced by the model.
#' @param std.lv Fix latent variances to one for identification.
#' @param orthogonal Fix latent correlations to zero.
#' @param constraints Additional lavaan constraint syntax.
#' @details Requires lavaan. Fixed parameters, shared labels, cross-loadings,
#' residual covariances and smooth equality constraints are supported.
#' Inequalities are enforced on refit. Projection uses both directions for
#' inequality-constrained parameters, a conservative choice at a boundary.
#' Use regular identified models with positive degrees of freedom. Boundary
#' solutions invalidate ordinary chi-square reference distributions.
#' @return A cfa_model for [method_projected_tkl()] and [evaluate_fit()]. Variables follow lavaan model order.
#' @examples
#' if (requireNamespace("lavaan", quietly = TRUE)) {
#'   S <- diag(6) * .64 + .36
#'   dimnames(S) <- list(letters[1:6], letters[1:6])
#'   m <- cfa_model("F =~ l*a + l*b + c + d + e + f", S)
#'   add_model_error(m, method_projected_tkl(), .04, fit = "refit")
#' }
#' @export
cfa_model <- function(
  syntax,
  population,
  std.lv = TRUE,
  orthogonal = FALSE,
  constraints = ""
) {
  if (!requireNamespace("lavaan", quietly = TRUE)) {
    stop("Install lavaan for CFA.")
  }
  check_matrix(population, "population", TRUE)
  if (
    is.null(colnames(population)) ||
      anyDuplicated(colnames(population)) ||
      !identical(rownames(population), colnames(population))
  ) {
    stop("Supply matching unique row and column names.")
  }
  args <- list(
    model = syntax,
    std.lv = std.lv,
    orthogonal = orthogonal,
    constraints = constraints,
    correlation = FALSE,
    sample.cov.rescale = FALSE,
    se = "none",
    meanstructure = FALSE,
    estimator = "ML",
    fixed.x = FALSE
  )
  fit <- fit_cfa(args, population)
  O <- as.matrix(lavaan::lavInspect(fit, "cov.ov"))
  if (!setequal(colnames(O), colnames(population))) {
    stop("CFA variables must match population.")
  }
  O <- population[colnames(O), colnames(O)]
  if (max(abs(O - lavaan::lavInspect(fit, "cov.ov"))) > 1e-6) {
    stop("The CFA must reproduce population within 1e-6.")
  }
  u <- diag(lavaan::lavInspect(fit, "theta"))
  if (any(u <= 0)) {
    stop("Positive residual variances are required.")
  }
  D <- lavaan::lavInspect(fit, "delta")
  if (!is.matrix(D) || nrow(D) != sum(lower.tri(O, diag = TRUE))) {
    stop("Only single-group covariance CFA is supported.")
  }
  # lavaan's delta is with respect to the unconstrained free parameters.
  J <- fit@Model@con.jac
  eq <- attr(J, "ceq.idx")
  if (length(eq)) {
    Q <- qr(t(J[eq, , drop = FALSE]), tol = 1e-9)
    D <- D %*% qr.Q(Q, complete = TRUE)[, -seq_len(Q$rank), drop = FALSE]
  }
  df <- as.numeric(lavaan::fitMeasures(fit, "df"))
  if (df <= 0 || qr(D)$rank != ncol(D)) {
    stop("Use an identified CFA with positive df.")
  }
  structure(
    list(
      Rpop = O,
      h2 = 1 - u,
      df = df,
      delta = D,
      args = args,
      analysis = "cfa"
    ),
    class = "cfa_model"
  )
}

fit_cfa <- function(args, S, n = 1000L) {
  fit <- do.call(lavaan::cfa, c(args, list(sample.cov = S, sample.nobs = n)))
  if (
    !lavaan::lavInspect(fit, "converged") ||
      !lavaan::lavInspect(fit, "post.check")
  ) {
    stop("CFA did not converge to an admissible solution.")
  }
  fit
}

cfa_projection <- function(mod) {
  V <- chol(mod$Rpop)
  p <- nrow(V)
  ix <- which(lower.tri(V, diag = TRUE), arr.ind = TRUE)
  w <- sqrt(1 + (ix[, 1] != ix[, 2]))
  K <- forwardsolve(t(V), diag(p))
  tangent <- vapply(
    seq_len(ncol(mod$delta)),
    function(j) {
      A <- matrix(0, p, p)
      A[ix] <- mod$delta[, j]
      A[upper.tri(A)] <- t(A)[upper.tri(A)]
      (K %*% A %*% t(K))[ix] * w
    },
    numeric(length(w))
  )
  # For E = V' H V, enforce diag(E) = 0 and tr(H) = 0 explicitly.
  # Constrained CFAs need not contain item or overall scale directions.
  diagonal <- V[ix[, 1], , drop = FALSE] * V[ix[, 2], , drop = FALSE] * w
  basis <- qr(cbind(diagonal, diag(p)[ix], tangent), tol = 1e-6)
  if (basis$rank >= length(w)) {
    stop("No residual direction satisfies the CFA and correlation constraints.")
  }
  list(V = V, ix = ix, weight = w, basis = basis)
}

score_cfa <- function(mod, S, fit) {
  check_matrix(S, "Sigma", TRUE)
  O <- mod$Rpop
  if (nrow(S) != nrow(O)) {
    stop("Sigma and Rpop must have the same dimensions.")
  }
  if (!is.null(colnames(S)) && !identical(colnames(S), colnames(O))) {
    stop("Supply Sigma in CFA model order.")
  }
  dimnames(S) <- dimnames(O)
  if (fit == "refit") {
    fitted <- fit_cfa(mod$args, S)
    O <- lavaan::lavInspect(fitted, "cov.ov")
  }
  scores <- fixed_values(S, O, mod$df)
  data.frame(
    fit = fit,
    discrepancy = scores$discrepancy,
    df = mod$df,
    rmsea = scores$rmsea,
    cfi = scores$cfi,
    converged = if (fit == "refit") TRUE else NA,
    boundary = NA
  )
}
