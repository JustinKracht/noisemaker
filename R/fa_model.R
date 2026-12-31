#' Define a standardized population factor model
#'
#' @param loadings A numeric items-by-factors loading matrix.
#' @param phi Factor correlation matrix in loading column order. Defaults
#'   to independent factors.
#' @param analysis Only `"efa"` is supported. Both fit conventions use
#'   exploratory factor analysis degrees of freedom.
#' @param x A loading matrix, a model from `fungible::simFA()`, a list with
#'   loadings, Phi and Rpop, or an existing fa_model.
#' @return An `fa_model` with loadings, Phi, Rpop, communalities, analysis
#'   and degrees of freedom. Conversion uses the population model before
#'   any simulated error.
#' @examples
#' mod <- fa_model(matrix(.6, 6, 1))
#' mod
#' @export
fa_model <- function(loadings, phi = NULL, analysis = "efa") {
  if (!identical(analysis, "efa")) {
    stop("Only analysis = 'efa' is supported.")
  }
  if (
    !is.matrix(loadings) ||
      !is.numeric(loadings) ||
      !ncol(loadings) ||
      !nrow(loadings) ||
      any(!is.finite(loadings))
  ) {
    stop("loadings must be a nonempty finite numeric matrix.")
  }
  k <- ncol(loadings)
  if (is.null(phi)) {
    phi <- diag(k)
  }
  check_matrix(phi, "phi", TRUE)
  if (nrow(phi) != k) {
    stop("phi must have one row per loading column.")
  }
  for (labels in dimnames(phi)) {
    if (
      !is.null(labels) &&
        !is.null(colnames(loadings)) &&
        !identical(labels, colnames(loadings))
    ) {
      stop("Factor names or order disagree.")
    }
  }
  O <- tcrossprod(loadings %*% phi, loadings)
  diag(O) <- 1
  as_fa_model(list(loadings = loadings, Phi = phi, Rpop = O))
}

#' @rdname fa_model
#' @export
as_fa_model <- function(x) {
  if (is.matrix(x)) {
    return(fa_model(x))
  }
  m <- check_model(x)
  if (isTRUE(m$cn$ModelError$ModelError)) {
    warning(
      "Using the original population model without simulated error.",
      call. = FALSE
    )
  }
  df <- efa_df(nrow(m$loadings), ncol(m$loadings))
  structure(
    list(
      loadings = m$loadings,
      Phi = m$Phi,
      Rpop = m$Rpop,
      h2 = m$h2,
      analysis = "efa",
      df = df
    ),
    class = "fa_model"
  )
}

#' @export
print.fa_model <- function(x, ...) {
  k <- ncol(x$loadings)
  cat(sprintf(
    "<fa_model> %d items, %d %s, %d EFA degrees of freedom\n",
    nrow(x$loadings),
    k,
    ngettext(k, "factor", "factors"),
    x$df
  ))
  invisible(x)
}
