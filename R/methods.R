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
#' @examples
#' method_tkl(eps = .2, n_minor = 20)
#' method_cb()
#' method_wb()
#' @export
method_tkl <- function(eps = NULL, n_minor = 50L, v_bounds = NULL,
                       eps_bounds = c(0, 1), max_minor_loading = NULL,
                       max_minor_count = 2L, max_tries = 100L, maxit = 5000L,
                       weights = c(1, 1)) {
  if (!is.numeric(weights) || length(weights) != 2L ||
      any(!is.finite(weights)) || any(weights <= 0) || !is.finite(sum(weights))) {
    stop("weights must contain two positive finite weights.")
  }
  ctrl <- list(eps = eps, NMinorFac = n_minor, eps_bounds = eps_bounds,
               WmaxLoading = max_minor_loading, NWmaxLoading = max_minor_count,
               max_tries = max_tries, maxit = maxit, weights = weights)
  if (!is.null(v_bounds)) ctrl$v_bounds <- v_bounds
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
  structure(list(name = "WB", calibration = calibration,
                 pilot = pilot, max_pilot = max_pilot), class = "noise_method")
}
