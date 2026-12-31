#' Configure a model error method
#'
#' @param eps Fixed epsilon for one TKL target. NULL uses .2 clipped to
#'   eps_bounds. Leave NULL for joint targets.
#' @param n_minor Number of minor factors.
#' @param v_bounds,eps_bounds Increasing bounds between zero and one. The default lower
#'   bound on v is .001 for positive targets and zero for perfect fit.
#' @param max_minor_loading Absolute loading threshold, or NULL for no limit.
#' @param max_minor_count Maximum number at or above the threshold per factor.
#' @param max_tries Maximum number of loading draws under a constraint.
#' @param maxit Maximum iterations per numerical solve.
#' @param weights Positive relative weights for RMSEA and CFI, respectively.
#' @param calibration Optional reusable [calibrate_wb()] result.
#' @param pilot,max_pilot Initial and maximum pilot sizes for new WB calibration.
#' @return A method specification for model error generation. TKL supports
#'   RMSEA, CFI or both. CB targets RMSEA per draw. WB targets median RMSEA.
#' @details Projected TKL uses a fixed `eps` between zero and one (default .2).
#' Larger values concentrate the initial perturbation on fewer minor factors.
#' The method removes the model tangent component in the Gaussian Fisher metric
#' and scales the remainder to the requested RMSEA. Both scoring modes use
#' the constrained [cfa_model()] tangent space or the full EFA space. The generating model is stationary but may
#' cease to minimize the discrepancy. Use fit = "refit" to check each draw.
#' Projection changes the loading interpretation, so v is NA. CFI is derived.
#' @examples
#' method_projected_tkl(eps = .5)
#' method_tkl(eps = .2, n_minor = 20)
#' method_cb()
#' method_wb()
#' @export
method_tkl <- function(
  eps = NULL,
  n_minor = 50L,
  v_bounds = NULL,
  eps_bounds = c(0, 1),
  max_minor_loading = NULL,
  max_minor_count = 2L,
  max_tries = 100L,
  maxit = 5000L,
  weights = c(1, 1)
) {
  if (
    !is.numeric(weights) ||
      length(weights) != 2L ||
      !all(is.finite(weights)) ||
      any(weights <= 0) ||
      !is.finite(sum(weights))
  ) {
    stop("weights must contain two positive finite weights.")
  }
  ctrl <- list(
    eps = eps,
    NMinorFac = n_minor,
    eps_bounds = eps_bounds,
    WmaxLoading = max_minor_loading,
    NWmaxLoading = max_minor_count,
    max_tries = max_tries,
    maxit = maxit,
    weights = weights
  )
  if (!is.null(v_bounds)) {
    ctrl$v_bounds <- v_bounds
  }
  tkl_options(ctrl)
  structure(list(name = "TKL", control = ctrl), class = "noise_method")
}

#' @rdname method_tkl
#' @export
method_cb <- function() {
  structure(list(name = "CB"), class = "noise_method")
}

#' @rdname method_tkl
#' @export
method_wb <- function(calibration = NULL, pilot = 128L, max_pilot = 4096L) {
  if (!is.null(calibration) && !inherits(calibration, "wb_calibration")) {
    stop("calibration must come from calibrate_wb().")
  }
  check_number(pilot, "pilot", 16, integer = TRUE)
  check_number(max_pilot, "max_pilot", pilot, integer = TRUE)
  structure(
    list(
      name = "WB",
      calibration = calibration,
      pilot = pilot,
      max_pilot = max_pilot
    ),
    class = "noise_method"
  )
}

#' @rdname method_tkl
#' @export
method_projected_tkl <- function(eps = .2, n_minor = 50L) {
  check_number(eps, "eps", 0, 1)
  check_number(n_minor, "n_minor", 1, integer = TRUE)
  structure(
    list(name = "Projected TKL", eps = eps, n_minor = n_minor),
    class = "noise_method"
  )
}
