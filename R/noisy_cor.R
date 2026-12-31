#' Extract draw-level population fit diagnostics
#'
#' @param x A result from [add_model_error()].
#' @param refit If TRUE, append separately labelled ML EFA scores. Previously
#'   computed refit scores are reused. Failed draws retain missing refit scores.
#' @return A data frame with one row per draw. Attempts count loading draws,
#'   not objective evaluations. Convergence indicates successful generation,
#'   including target checks for TKL, projected TKL and CB. The WB precision is in `m`.
#'   See `x$method$calibration$history` for WB pilot diagnostics. A retained
#'   TKL miss includes the best candidate's indices and parameters.
#' @examples
#' set.seed(42)
#' mod <- fa_model(matrix(.6, 6, 1))
#' x <- add_model_error(mod, method_cb(), rmsea = .05, n = 2)
#' fit_indices(x)
#' fit_indices(x, refit = TRUE)
#' @export
fit_indices <- function(x, refit = FALSE) {
  if (!inherits(x, "noisy_cor")) {
    stop("x must be a noisy_cor result.")
  }
  if (!isTRUE(refit) && !isFALSE(refit)) {
    stop("refit must be TRUE or FALSE.")
  }
  rows <- x$fit
  if (!refit) {
    return(rows)
  }
  rows$refit_rmsea <- rows$refit_cfi <- NA_real_
  rows$refit_error <- NA_character_
  for (i in which(rows$converged)) {
    if (x$settings$fit == "refit") {
      rows$refit_rmsea[i] <- rows$rmsea[i]
      rows$refit_cfi[i] <- rows$cfi[i]
    } else {
      score <- tryCatch(
        evaluate_fit(x$model, x[[i]], "refit"),
        error = identity
      )
      if (inherits(score, "error")) {
        rows$refit_error[i] <- conditionMessage(score)
      } else {
        rows$refit_rmsea[i] <- score$rmsea
        rows$refit_cfi[i] <- score$cfi
      }
    }
  }
  rows
}

#' @export
print.noisy_cor <- function(x, ...) {
  d <- dim(x$sigma)
  cat(sprintf(
    "<noisy_cor> %s (%s) | %d x %d | %d of %d draws succeeded\n",
    x$method$name,
    x$settings$fit,
    d[1],
    d[2],
    sum(x$fit$converged),
    d[3]
  ))
  invisible(x)
}

#' @export
as.array.noisy_cor <- function(x, ...) x$sigma

#' @export
as.matrix.noisy_cor <- function(x, ...) {
  if (dim(x$sigma)[3] != 1L) {
    stop("Use x[[i]] or as.array(x) for multiple draws.")
  }
  x[[1L]]
}

#' @export
`[[.noisy_cor` <- function(x, i, ...) {
  if (is.character(i)) {
    return(NextMethod())
  }
  check_number(i, "i", 1, dim(x$sigma)[3], integer = TRUE)
  x$sigma[,, i]
}
