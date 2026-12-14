#' Optimize TKL parameters to find a solution with target RMSEA and CFI values
#'
#' Find the optimal W matrix such that the RMSEA and CFI values are as close as
#' possible to the user-specified target values.
#'
#' @param mod A \code{\link[fungible]{simFA}} model object.
#' @param target_rmsea (scalar) Target RMSEA value.
#' @param target_cfi (scalar) Target CFI value.
#' @param tkl_ctrl (list) A control list containing the following TKL-specific
#'   arguments:
#'   * weights (vector) Vector of length two indicating how much weight to give
#'   RMSEA and CFI, e.g., `c(1,1)` (default) gives equal weight
#'   to both indices; `c(1,0)` ignores the CFI value.
#'   * v_start (scalar) Starting value to use for \eqn{\nu}, the proportion
#'   of uniqueness variance reallocated to the minor common factors. Note that
#'   only `v` as a proportion of the unique (not total) variance is supported
#'   in this function.
#'   * eps_start (scalar) Starting value to use for \eqn{\epsilon}, which
#'   controls how common variance is distributed among the minor common factors.
#'   * v_bounds (vector) A vector of length two specifying the lowest and highest acceptable values of \eqn{\nu}.
#'   * eps_bounds (vector) A vector of length two specifying the lowest and highest acceptable values of \eqn{\epsilon}.
#'   * NMinorFac (scalar) Number of minor common factors.
#'   * WmaxLoading (scalar) Threshold value for `NWmaxLoading`.
#'   * NWmaxLoading (scalar) Maximum number of absolute loadings \eqn{\ge}
#'   `WmaxLoading` in any column of \eqn{W}.
#'   * penalty (scalar) Penalty applied to objective function if the
#'   `NmaxLoading` condition isn't satisfied.
#'   * optim_type (character)  Which optimization function to use,
#'   \code{\link[stats]{optim}} or \code{\link[GA]{ga}}?
#'   \code{\link[stats]{optim}} is faster, but might not converge in some cases.
#'   If \code{\link[stats]{optim}} doesn't converge, \link[GA]{ga} will be used
#'   as a fallback option.
#'   * max_tries (numeric) Maximum total optim attempts including the initial start.
#'   * factr (numeric) controls the convergence of the "L-BFGS-B" method.
#'   Convergence occurs when the reduction in the objective is within this
#'   factor of the machine tolerance. Default is 1e6, that is a tolerance of
#'   about 1e-10. (when using \code{\link[stats]{optim}}).
#'   * maxit (number) Maximum number of iterations to use (when using
#'   \code{\link[stats]{optim}}).
#'   * ncores (boolean/scalar) Controls whether \link[GA]{ga} optimization is done in
#'   parallel. If `TRUE`, uses the maximum available number of processor cores.
#'   If `FALSE`, does not use parallel processing. If an integer is provided,
#'   that's how many processor cores will be used (if available).
#' @md
#'
#' @details This function attempts to find optimal values of the TKL parameters
#'   \eqn{\nu} and \eqn{\epsilon} such that the resulting correlation
#'   matrix with model error (\eqn{\Sigma}) has population RMSEA and/or CFI
#'   values that are close to the user-specified values. It is important to note
#'   that solutions are not guaranteed to produce RMSEA and CFI values that are
#'   reasonably close to the target values; in fact, some combinations of RMSEA
#'   and CFI will be difficult or impossible to obtain for certain models (see
#'   Lai & Green, 2016). It can be particularly difficult to find good solutions
#'   when additional restrictions are placed on the minor factor loadings (i.e.,
#'   using the `WmaxLoading` and `NWmaxLoading` arguments).
#'
#'   Optimization is fastest when the `optim_type = optim` optimization method
#'   is chosen. This indicates that optimization should be done using the
#'   `L-BFGS-B` algorithm implemented in the \code{\link[stats]{optim}}
#'   function. However, this method can sometimes fail to find a solution.
#'   In that case, I recommend setting `optim_type = ga`, which indicates that a
#'   genetic algorithm (implemented in \code{\link[GA]{ga}}) will be used.
#'   This method takes longer than \code{\link{optim}} but is more likely to
#'   find a solution.
#'
#'   Exact fit uses zero minor variance unless explicit bounds exclude it.
#'   A missed active target by more than 0.001 produces a warning.
#'   A violation of the final loading constraints is an error.
#'
#' @export
#' @references Tucker, L. R., Koopman, R. F., & Linn, R. L. (1969). Evaluation
#'   of factor analytic research procedures by means of simulated correlation
#'   matrices. *Psychometrika*, *34*(4), 421–459.
#'   <https://doi.org/10/chcxvf>

tkl <- function(mod,
                target_rmsea = NULL,
                target_cfi = NULL,
                tkl_ctrl = list()) {

  mod <- check_model(mod)
  check_targets(target_rmsea, target_cfi)
  O <- mod$Rpop
  p <- nrow(O)
  df <- efa_df(p, ncol(mod$loadings))
  ctrl <- tkl_options(tkl_ctrl)
  weights <- active_weights(ctrl$weights, target_rmsea, target_cfi)
  perfect_r <- weights[1] > 0 && target_rmsea == 0
  perfect_c <- weights[2] > 0 && target_cfi == 1
  exact <- perfect_r || perfect_c
  if (exact && any(weights > 0 & !c(perfect_r, perfect_c))) {
    stop("Inconsistent perfect-fit targets.")
  }
  if (exact && "v_bounds" %in% names(tkl_ctrl) && ctrl$v_bounds[1] > 0) {
    stop("Exact fit requires v_bounds to include zero.")
  }

  V <- chol(O)
  W <- matrix(0, p, ctrl$NMinorFac)
  loss <- function(par, details = FALSE) {
    tkl_loss(par, O, V, W, 1 - mod$h2, df, target_rmsea, target_cfi,
             weights, ctrl$WmaxLoading, ctrl$NWmaxLoading, ctrl$penalty, details)
  }
  if (exact) {
    W[] <- 1
    return(loss(c(0, ctrl$eps_bounds[1]), TRUE))
  }

  lower <- c(ctrl$v_bounds[1], ctrl$eps_bounds[1])
  upper <- c(ctrl$v_bounds[2], ctrl$eps_bounds[2])
  # Positive residual variance protects against rank loss even at eps = 1.
  upper[1] <- min(upper[1], 1 - 1e-10)
  if (lower[1] >= upper[1]) stop("No numerically safe v within v_bounds.")
  start <- function() stats::runif(2, lower, upper)
  initial <- start()
  if (!is.null(ctrl$v_start)) initial[1] <- ctrl$v_start
  if (!is.null(ctrl$eps_start)) initial[2] <- ctrl$eps_start
  if (any(initial < lower | initial > upper)) stop("Starting value outside safe bounds.")
  W <- MASS::mvrnorm(p, rep(0, ctrl$NMinorFac), diag(ctrl$NMinorFac))
  par <- tkl_search(loss, initial, start, lower, upper, ctrl)
  if (any(!is.finite(par)) || any(par < lower | par > upper)) {
    stop("Solver returned parameters outside bounds.")
  }
  out <- loss(par, TRUE)
  if (loading_violation(out$W, ctrl$WmaxLoading, ctrl$NWmaxLoading)) {
    stop("No solution satisfying the minor loading constraint was found.")
  }
  if ((weights[1] > 0 && abs(out$rmsea - target_rmsea) > .001) ||
      (weights[2] > 0 && abs(out$cfi - target_cfi) > .001)) {
    warning("TKL missed an active target by more than 0.001. Check rmsea and cfi.",
            call. = FALSE)
  }
  out
}

tkl_options <- function(x) {
  opts <- list(weights = c(1, 1), v_start = NULL, eps_start = NULL,
               v_bounds = c(.001, 1), eps_bounds = c(0, 1), NMinorFac = 50,
               WmaxLoading = NULL, NWmaxLoading = 2, debug = FALSE,
               penalty = 1e6, optim_type = "optim", max_tries = 100,
               factr = 1e6, maxit = 5000, ncores = FALSE)
  if (!is.list(x) || (length(x) && is.null(names(x))) ||
      anyDuplicated(names(x)) || !all(names(x) %in% names(opts))) {
    stop("Use unique, known names in tkl_ctrl.")
  }
  opts[names(x)] <- x
  for (name in c("v_bounds", "eps_bounds")) {
    b <- opts[[name]]
    if (!is.numeric(b) || length(b) != 2 || any(!is.finite(b)) ||
        b[1] < 0 || b[2] > 1 || b[1] >= b[2]) {
      stop(name, " must have two increasing bounds in [0, 1].")
    }
  }
  for (name in c("v_start", "eps_start")) {
    b <- opts[[sub("start", "bounds", name)]]
    if (!is.null(opts[[name]])) check_number(opts[[name]], name, b[1], b[2])
  }
  for (name in c("NMinorFac", "maxit", "max_tries")) {
    check_number(opts[[name]], name, 1, integer = TRUE)
  }
  check_number(opts$NWmaxLoading, "NWmaxLoading", 0, integer = TRUE)
  if (!is.null(opts$WmaxLoading)) check_number(opts$WmaxLoading, "WmaxLoading", .Machine$double.xmin)
  check_number(opts$penalty, "penalty", 0)
  check_number(opts$factr, "factr", 0)
  if (!isTRUE(opts$debug) && !isFALSE(opts$debug)) stop("Invalid debug.")
  if (!isTRUE(opts$ncores) && !isFALSE(opts$ncores)) check_number(opts$ncores, "ncores", 1, integer = TRUE)
  if (length(opts$optim_type) != 1L || !is.character(opts$optim_type) ||
      !opts$optim_type %in% c("optim", "ga")) stop("Invalid optim_type.")
  opts
}

tkl_search <- function(loss, initial, start, lower, upper, ctrl,
                       optimizer = stats::optim) {
  if (ctrl$optim_type == "optim") {
    control <- list(factr = ctrl$factr, maxit = ctrl$maxit)
    if (ctrl$debug) control <- c(control, list(trace = 5, REPORT = 1))
    for (attempt in seq_len(ctrl$max_tries)) {
      par <- if (attempt == 1) initial else start()
      opt <- tryCatch(
        optimizer(par, loss, method = "L-BFGS-B", lower = lower, upper = upper,
                  control = control),
        error = function(e) NULL
      )
      if (!is.null(opt) && opt$convergence == 0) return(opt$par)
    }
    warning("optim() failed to converge, using ga() instead.", call. = FALSE)
  }
  ga <- GA::ga(type = "real-valued", fitness = function(x) -loss(x),
               lower = lower, upper = upper, popSize = 50, maxiter = 1000,
               run = 100, parallel = ctrl$ncores, monitor = FALSE)
  ga@solution[1, ]
}
