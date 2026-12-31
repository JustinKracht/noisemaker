#' Wu & Browne model error method
#'
#' Generate a population correlation matrix using the model described in Wu and
#' Browne (2015).
#'
#' @param mod An [fa_model()] or `fungible::simFA()` model object.
#' @param target_rmsea (scalar) Target RMSEA value.
#' @param wb_mod Reusable output of `calibrate_wb()` or a legacy
#'   `get_wb_mod()` regression for fixed fit.
#' @param fit Target `"fixed"` (default) or ML EFA `"refit"` RMSEA.
#' @param adjust_target If FALSE use raw precision 1 / target_rmsea^2.
#' @return A list containing the correlation draw and precision m.
#'   The diagnostics attribute contains the calibration when used.
#'
#' @references Wu, H., & Browne, M. W. (2015). Quantifying adventitious error in
#'   a covariance structure as a random effect. *Psychometrika*, *80*(3),
#'   571–600. <https://doi.org/10.1007/s11336-015-9451-3>
#'
#' @export
#' @details Draw a covariance matrix from IW(m, m Omega) and standardize
#'   it to a correlation matrix. Calibration targets the distribution median,
#'   so individual draws will vary. Reuse a calibration across repeated calls.
#'
#' @examples
#' Lambda <- kronecker(diag(3), matrix(.6, 5, 1))
#' Phi <- matrix(.3, 3, 3)
#' diag(Phi) <- 1
#' mod <- fa_model(Lambda, Phi)
#'
#' set.seed(42)
#' wb(mod, target_rmsea = 0.05)

wb <- function(
  mod,
  target_rmsea,
  wb_mod = NULL,
  adjust_target = TRUE,
  fit = "fixed"
) {
  check_fit(fit)

  mod <- check_model(mod)
  check_number(target_rmsea, "target_rmsea", 0, 1)
  if (
    !is.logical(adjust_target) ||
      length(adjust_target) != 1L ||
      is.na(adjust_target)
  ) {
    stop("adjust_target must be TRUE or FALSE.")
  }
  if (target_rmsea == 0) {
    return(list(Sigma = mod$Rpop, m = Inf))
  }
  calibration <- NULL
  if (!adjust_target) {
    m <- target_rmsea^-2
  } else if (inherits(wb_mod, "lm")) {
    if (fit != "fixed") {
      stop("Legacy wb_mod requires fixed fit.")
    }
    predicted <- stats::predict(
      wb_mod,
      newdata = data.frame(rmsea_medians = target_rmsea)
    )
    check_number(
      predicted,
      "calibrated target_rmsea",
      sqrt(.Machine$double.xmin),
      1
    )
    m <- predicted^-2
  } else {
    if (is.null(wb_mod)) {
      wb_mod <- calibrate_wb(mod, target_rmsea, fit)
    }
    check_calibration(wb_mod, mod, target_rmsea, fit)
    calibration <- wb_mod
    m <- wb_mod$m
  }
  check_number(m, "WB precision", nrow(mod$Rpop))
  S <- stats::cov2cor(iw_draw(chol(mod$Rpop), m))
  structure(list(Sigma = S, m = m), diagnostics = calibration)
}

check_calibration <- function(wb_mod, mod, target_rmsea, fit) {
  if (
    !inherits(wb_mod, "wb_calibration") ||
      !identical(wb_mod$omega, mod$Rpop) ||
      wb_mod$k != ncol(mod$loadings) ||
      wb_mod$target != target_rmsea ||
      wb_mod$fit != fit
  ) {
    stop("wb_mod must match the model, target and fit.")
  }
  check_number(wb_mod$m, "WB precision", nrow(mod$Rpop))
}
