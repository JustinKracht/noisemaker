#' Objective function for optimizing RMSEA and CFI
#'
#' This is the objective function that is minimized by the \code{\link{tkl}} function.
#'
#' @param par (vector) Values of model error variance (\eqn{\nu_{\textrm{e}}}) and
#'   epsilon (\eqn{\epsilon}).
#' @param Rpop (matrix) The model-implied correlation matrix.
#' @param W (matrix) Matrix of provisional minor common factor loadings with
#'   unit column variances.
#' @param p (scalar) Number of variables.
#' @param u (vector) Uniquenesses after major factors.
#' @param df (scalar) Model degrees of freedom.
#' @param target_rmsea (scalar) Target RMSEA value.
#' @param target_cfi (scalar) Target CFI value.
#' @param weights (vector) Vector of length two indicating how much weight to
#'   give RMSEA and CFI, e.g., `c(1,1)` (default) gives equal weight to both
#'   indices; `c(1,0)` ignores the CFI value.
#' @param WmaxLoading (scalar) Threshold value for `NWmaxLoading`.
#' @param NWmaxLoading (scalar) Maximum number of absolute loadings \eqn{\ge}
#'   `WmaxLoading` in any column of `W`.
#' @param penalty (scalar) Large (positive) penalty value to apply if the
#'   NWmaxLoading condition is violated.
#' @param return_values (boolean) If `TRUE`, return the objective function value
#'   along with `Rpop`, `RpopME`, `W`, `RMSEA`, `CFI`, `v`, and `eps` values. If
#'   `FALSE`, return only the objective function value.
#'
#' @return The objective function value, or a list that also contains the
#'   matrices, fit indices and parameters if `return_values` is `TRUE`.
#' @export
#'
#' @examples
#' set.seed(42)
#' mod <- fa_model(matrix(.6, 6, 1))
#' W <- scale(matrix(rnorm(6 * 10), 6, 10))
#' obj_func(
#'   par = c(.1, .2),
#'   Rpop = mod$Rpop,
#'   W = W,
#'   p = 6,
#'   u = 1 - mod$h2,
#'   df = mod$df,
#'   target_rmsea = .05,
#'   target_cfi = .95
#' )

obj_func <- function(
  par,
  Rpop,
  W,
  p,
  u,
  df,
  target_rmsea,
  target_cfi,
  weights = c(1, 1),
  WmaxLoading = NULL,
  NWmaxLoading = 2,
  penalty = 0,
  return_values = FALSE
) {
  V <- check_matrix(Rpop, "Rpop", TRUE)
  check_number(df, "df", 1)
  check_number(p, "p", 1, integer = TRUE)
  if (
    p != nrow(V) ||
      !is.matrix(W) ||
      !is.numeric(W) ||
      nrow(W) != p ||
      !ncol(W) ||
      !all(is.finite(W)) ||
      !is.numeric(u) ||
      length(u) != p ||
      !all(is.finite(u)) ||
      any(u <= 0)
  ) {
    stop("Invalid W, p or u.")
  }
  if (
    !is.numeric(par) ||
      length(par) != 2 ||
      !all(is.finite(par)) ||
      any(par < 0 | par > 1)
  ) {
    stop("Invalid par.")
  }
  weights <- active_weights(weights, target_rmsea, target_cfi)
  tkl_loss(
    par,
    Rpop,
    V,
    W,
    u,
    df,
    target_rmsea,
    target_cfi,
    weights,
    WmaxLoading,
    NWmaxLoading,
    penalty,
    return_values
  )
}

active_weights <- function(weights, r, cfi) {
  if (
    !is.numeric(weights) ||
      length(weights) != 2L ||
      !all(is.finite(weights)) ||
      any(weights < 0)
  ) {
    stop("Invalid weights.")
  }
  weights[c(is.null(r), is.null(cfi))] <- 0
  if (sum(weights) == 0 || !is.finite(sum(weights))) {
    stop("No positive active weights.")
  }
  if (weights[1] > 0) {
    check_number(r, "target_rmsea", 0, 1)
  }
  if (weights[2] > 0) {
    check_number(cfi, "target_cfi", 0, 1)
  }
  unname(weights / sum(weights))
}

loading_violation <- function(W, threshold, limit) {
  !is.null(threshold) && any(colSums(abs(W) >= threshold) > limit)
}

tkl_loss <- function(
  par,
  Rpop,
  V,
  W,
  u,
  df,
  r,
  cfi,
  weights,
  threshold,
  limit,
  penalty,
  return_values = FALSE,
  refit = NULL
) {
  v <- unname(par[1])
  eps <- unname(par[2])
  candidate <- tkl_candidate(v, eps, Rpop, W, u)
  if (is.character(candidate)) {
    if (return_values) {
      stop(candidate)
    }
    return(1e20)
  }
  W <- candidate$W
  S <- candidate$S
  fit <- if (is.null(refit)) {
    fit_values(candidate$U, V, df)
  } else {
    evaluate_fit(refit, S, "refit")
  }
  loss <- penalty * loading_violation(W, threshold, limit)
  if (weights[1] > 0) {
    loss <- loss + weights[1] * ((fit$rmsea - r) / if (r == 0) 1 else r)^2
  }
  if (weights[2] > 0) {
    if (is.na(fit$cfi)) {
      if (return_values) {
        stop("CFI is undefined for an independence baseline.")
      }
      return(1e20)
    }
    loss <- loss +
      weights[2] * ((fit$cfi - cfi) / if (cfi == 1) 1 else 1 - cfi)^2
  }
  if (!return_values) {
    return(loss)
  }
  dimnames(S) <- dimnames(Rpop)
  list(
    fn_value = loss,
    Rpop = Rpop,
    RpopME = S,
    W = W,
    rmsea = fit$rmsea,
    cfi = fit$cfi,
    v = v,
    eps = eps
  )
}
