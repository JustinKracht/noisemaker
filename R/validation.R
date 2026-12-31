check_number <- function(x, name, low = -Inf, high = Inf, integer = FALSE) {
  if (
    !is.numeric(x) ||
      length(x) != 1L ||
      !is.null(dim(x)) ||
      !is.finite(x) ||
      x < low ||
      x > high ||
      (integer && (x != floor(x) || x > .Machine$integer.max))
  ) {
    stop(
      sprintf(
        "`%s` must be one finite %s in [%s, %s].",
        name,
        if (integer) "integer" else "number",
        low,
        high
      ),
      call. = FALSE
    )
  }
}

check_targets <- function(r, cfi) {
  if (is.null(r) && is.null(cfi)) {
    stop("Specify target_rmsea or target_cfi.")
  }
  if (!is.null(r)) {
    check_number(r, "target_rmsea", 0, 1)
  }
  if (!is.null(cfi)) check_number(cfi, "target_cfi", 0, 1)
}

efa_df <- function(p, k) {
  check_number(k, "k", 0, p - 1, integer = TRUE)
  df <- choose(p, 2) - p * k + choose(k, 2)
  if (df <= 0) {
    stop("EFA degrees of freedom must be positive.")
  }
  df
}

check_matrix <- function(x, name, correlation = FALSE) {
  if (
    !is.matrix(x) ||
      !is.numeric(x) ||
      !nrow(x) ||
      any(!is.finite(x)) ||
      !isSymmetric(unname(x), tol = 1e-10)
  ) {
    stop(name, " must be a finite symmetric matrix.")
  }
  if (correlation && any(abs(diag(x) - 1) > 1e-8)) {
    stop(name, " must have unit diagonal.")
  }
  tryCatch(chol(x), error = function(e) {
    stop(name, " must be positive definite.")
  })
}

check_model <- function(mod) {
  if (!is.list(mod) || !all(c("loadings", "Phi", "Rpop") %in% names(mod))) {
    stop("`mod` must contain loadings, Phi and Rpop.")
  }
  L <- mod$loadings
  if (!is.matrix(L) || !is.numeric(L) || !ncol(L) || any(!is.finite(L))) {
    stop("loadings must be a finite numeric matrix.")
  }
  check_matrix(mod$Phi, "Phi", TRUE)
  check_matrix(mod$Rpop, "Rpop", TRUE)
  if (ncol(L) != nrow(mod$Phi) || nrow(L) != nrow(mod$Rpop)) {
    stop("Incompatible model dimensions.")
  }
  implied <- tcrossprod(L %*% mod$Phi, L)
  h2 <- diag(implied)
  if (any(h2 >= 1)) {
    stop("Uniquenesses must be positive.")
  }
  if (
    !is.null(mod$h2) &&
      (!is.numeric(mod$h2) ||
        length(mod$h2) != nrow(L) ||
        any(!is.finite(mod$h2)) ||
        any(abs(mod$h2 - h2) > 1e-7))
  ) {
    stop("h2 disagrees with loadings and Phi.")
  }
  diag(implied) <- 1
  if (any(abs(mod$Rpop - implied) > 1e-7)) {
    stop("Rpop disagrees with loadings and Phi.")
  }
  mod$h2 <- h2
  mod
}
