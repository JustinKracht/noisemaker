#' Simulate a population correlation matrix with model error
#'
#' This tool lets the user generate a population correlation matrix with model
#' error using one of three methods: (1) the Tucker, Koopman, and Linn (TKL;
#' 1969) method, (2) the Cudeck and Browne (CB; 1992) method, or (3) the Wu and
#' Browne (WB; 2015) method. If the CB or WB methods are used, the user can
#' specify the desired RMSEA value. If the TKL method is used, an optimization
#' procedure finds a solution that produces RMSEA and/or CFI values that are
#' close to the user-specified values.
#'
#' @param mod A \code{\link[fungible]{simFA}} model object.
#' @param method (character) Model error method to use ("TKL", "CB", or "WB").
#' @param target_rmsea (scalar) Target RMSEA value.
#' @param target_cfi (scalar) Target CFI value.
#' @param tkl_ctrl (list) A control list containing the following TKL-specific
#'   arguments. See the \code{\link{tkl}} help file for more details.
#' @param wb_mod A reusable [calibrate_wb()] result or legacy fixed-fit regression.
#' @param fit Use `"fixed"` (default) for the generating model or `"refit"`
#'   for ML EFA. This choice controls both generation and reported indices.
#'   WB targets a distribution median, so individual draws vary.
#'
#' @return A list containing \eqn{\Sigma}, RMSEA and CFI values, and the TKL
#'   parameters (if applicable). The diagnostics attribute records the fit
#'   convention and any solver or calibration details.
#' @export
#'
#' @examples
#' mod <- fungible::simFA(Seed = 42)
#'
#' set.seed(42)
#' # Simulate a population correlation matrix using the TKL method with target
#' # RMSEA and CFI values specified.
#' noisemaker(mod, method = "TKL",
#'            target_rmsea = 0.05,
#'            target_cfi = 0.95,
#'            tkl_ctrl = list(optim_type = "optim"))
#'
#' # Simulate a population correlation matrix using the CB method with target
#' # RMSEA value specified.
#' noisemaker(mod, method = "CB",
#'            target_rmsea = 0.05)
#'
#' # Simulation a population correlation matrix using the WB method with target
#' # RMSEA value specified.
#' noisemaker(mod,
#'            method = "WB",
#'            target_rmsea = 0.05)
noisemaker <- function(mod,
                       method = c("TKL", "CB", "WB"),
                       target_rmsea = 0.05,
                       target_cfi = NULL,
                       tkl_ctrl = list(),
                       wb_mod = NULL, fit = "fixed") {
  check_fit(fit)

  if (missing(method)) method <- "TKL"
  if (!is.character(method) || length(method) != 1L ||
      !method %in% c("TKL", "CB", "WB")) {
    stop("`method` must be TKL, CB or WB.")
  }
  check_targets(target_rmsea, target_cfi)
  if (!is.null(target_cfi) && method != "TKL") stop("Only TKL supports target_cfi.")
  mod <- check_model(mod)
  if (isTRUE(mod$cn$ModelError$ModelError)) {
    warning(paste0("The `simFA()` object you provided includes model error",
                   " parameters that will be ignored by this function."))
  }

  out_list <- list(Sigma = NA,
                   rmsea = NA,
                   cfi = NA,
                   fn_value = NA,
                   m = NA,
                   v = NA,
                   eps = NA,
                   W = NA)

  diagnostics <- list(fit = fit)
  if (method == "TKL") {
    result <- tkl(mod, target_rmsea, target_cfi, tkl_ctrl, fit)
    out_list$Sigma <- result$RpopME
    fields <- c("rmsea", "cfi", "v", "eps", "W", "fn_value")
    out_list[fields] <- result[fields]
    diagnostics$solver <- attr(result, "diagnostics")
  } else {
    if (method == "WB") {
      result <- wb(mod, target_rmsea, wb_mod, fit = fit)
      out_list$Sigma <- result$Sigma
      out_list$m <- result$m
      diagnostics$calibration <- attr(result, "diagnostics")
    } else {
      out_list$Sigma <- cb(mod, target_rmsea, fit)
    }
    scores <- evaluate_fit(mod, out_list$Sigma, fit)
    out_list$rmsea <- scores$rmsea
    out_list$cfi <- scores$cfi
  }
  structure(out_list, diagnostics = diagnostics)
}
