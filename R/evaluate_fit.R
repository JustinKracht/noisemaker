#' Evaluate population fit against the generating model or an ML refit
#'
#' @param mod A [cfa_model()], [fa_model()], simFA model or list with loadings, Phi and Rpop.
#' @param Sigma A positive definite population correlation matrix in model order.
#' @param fit Use `"fixed"` (default) for the generating model or `"refit"`
#'   for maximum likelihood refitting of the CFA or EFA with the original
#'   number of factors. This evaluates an existing draw and does not retarget it.
#' @details A [cfa_model()] uses its constrained ML fit and CFA degrees of freedom
#' in both modes. Its boundary flag is NA. Other models use EFA degrees of freedom. The EFA refit uses two
#'   deterministic uniqueness starts and a lower uniqueness bound of 0.005.
#'   The best converged solution can be a local minimum. A failed refit
#'   raises an error. CFI is NA when the independence discrepancy is zero.
#' @return One data frame row giving fit mode, ML discrepancy, degrees of
#'   freedom, RMSEA, CFI and refit diagnostics. Convergence and boundary flags
#'   are NA for fixed fit. A boundary means a uniqueness is within 1e-6
#'   of the lower bound or one.
#' @examples
#' set.seed(42)
#' m <- fa_model(matrix(.6, 6, 1))
#' s <- noisemaker(m)$Sigma
#' evaluate_fit(m, s)
#' evaluate_fit(m, s, fit = "refit")
#' @export
evaluate_fit <- function(mod, Sigma, fit = "fixed") {
  check_fit(fit)
  if (inherits(mod, "cfa_model")) {
    return(score_cfa(mod, Sigma, fit))
  }
  mod <- check_model(mod)
  U <- check_matrix(Sigma, "Sigma", TRUE)
  p <- nrow(Sigma)
  if (p != nrow(mod$Rpop)) {
    stop("Sigma and Rpop must have the same dimensions.")
  }
  k <- ncol(mod$loadings)
  df <- efa_df(p, k)
  V <- chol(mod$Rpop)
  converged <- boundary <- NA
  if (fit == "refit") {
    result <- refit_efa(Sigma, k, 1 - mod$h2)
    converged <- result$converged
    psi <- result$uniquenesses
    boundary <- any(psi <= .005001 | psi >= .999999)
    fitted <- tcrossprod(unclass(result$loadings)) + diag(psi)
    fixed <- ml_discrepancy(U, V)
    V <- chol(fitted)
    if (
      all(1 - mod$h2 >= .005) &&
        ml_discrepancy(U, V) > fixed + 1e-7 * max(1, fixed)
    ) {
      stop("Refit is worse than the admissible generating model.")
    }
  }
  scores <- fit_values(U, V, df)
  data.frame(
    fit = fit,
    discrepancy = scores$discrepancy,
    df = df,
    rmsea = scores$rmsea,
    cfi = scores$cfi,
    converged = converged,
    boundary = boundary
  )
}

refit_efa <- function(Sigma, k, uniqueness, fitter = stats::factanal) {
  best <- NULL
  errors <- character()
  for (start in list(NULL, pmax(.005, uniqueness))) {
    candidate <- tryCatch(
      fitter(
        covmat = Sigma,
        factors = k,
        rotation = "none",
        start = start,
        control = list(lower = .005)
      ),
      error = function(e) e
    )
    if (inherits(candidate, "error")) {
      errors <- c(errors, conditionMessage(candidate))
      next
    }
    if (!isTRUE(candidate$converged) || !is.finite(candidate$criteria[1])) {
      next
    }
    if (is.null(best) || candidate$criteria[1] < best$criteria[1]) {
      best <- candidate
    }
  }
  if (is.null(best)) {
    stop("EFA refit failed. ", paste(unique(errors), collapse = " "))
  }
  best
}
