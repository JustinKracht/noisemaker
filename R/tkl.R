#' Optimize TKL parameters to find a solution with target RMSEA and CFI values
#'
#' Find the optimal W matrix such that the RMSEA and CFI values are as close as
#' possible to the user-specified target values.
#'
#' @param mod An [fa_model()] or `fungible::simFA()` model object.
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
#'   * eps (scalar) Fixed epsilon for one active target. Defaults to .2,
#'     clipped to eps_bounds. Explicit values must be within bounds.
#'   * optim_type defaults to `"auto"` for bracketed single-target or
#'     bounded multistart joint search. Explicit `"optim"` and `"ga"`
#'     retain the fixed-fit legacy solvers.
#'   * max_tries limits loading draws, or optimizer attempts in legacy mode.
#'   * penalty, factr, debug and ncores control legacy optimization.
#'   * maxit limits iterations per numerical solve.
#' @param fit Use `"fixed"` (default) or `"refit"` to target ML EFA fit.
#' @details The default solver holds W fixed during search, then redraws
#'   if the loading limit fails. It selects the first bracket for CFI
#'   or refit targets. A warning flags approximate solutions. Inspect
#'   `attr(result, "diagnostics")` for rejection counts and target status.
#'   Joint targets may have multiple solutions. A failed search does not
#'   establish infeasibility.
#'
#'   Exact fit uses zero minor variance unless explicit bounds exclude it.
#'   The default absolute tolerances are 1e-6 for fixed fit and 1e-5 for refit.
#'   A violation of the final loading constraints is an error.
#'
#' @return A list containing the objective function value (`fn_value`), the
#'   model-implied matrix (`Rpop`), the matrix with model error (`RpopME`),
#'   the minor factor loadings (`W`), `rmsea`, `cfi`, `v` and `eps`.
#'   The diagnostics attribute records the solver details.
#' @export
#' @references Tucker, L. R., Koopman, R. F., & Linn, R. L. (1969). Evaluation
#'   of factor analytic research procedures by means of simulated correlation
#'   matrices. *Psychometrika*, *34*(4), 421–459.
#'   <https://doi.org/10.1007/BF02290601>
#' @examples
#' set.seed(42)
#' Lambda <- kronecker(diag(3), matrix(.6, 5, 1))
#' Phi <- matrix(.3, 3, 3)
#' diag(Phi) <- 1
#' mod <- fa_model(Lambda, Phi)
#' result <- tkl(mod, target_rmsea = .05)
#' result$rmsea
#' result$cfi

tkl <- function(
  mod,
  target_rmsea = NULL,
  target_cfi = NULL,
  tkl_ctrl = list(),
  fit = "fixed"
) {
  check_fit(fit)

  mod <- check_model(mod)
  check_targets(target_rmsea, target_cfi)
  O <- mod$Rpop
  p <- nrow(O)
  df <- efa_df(p, ncol(mod$loadings))
  ctrl <- tkl_options(tkl_ctrl)
  weights <- active_weights(ctrl$weights, target_rmsea, target_cfi)
  auto <- ctrl$optim_type == "auto"
  if (!auto && fit == "refit") {
    stop("Refit requires the auto solver.")
  }
  if (!is.null(ctrl$eps) && (!auto || all(weights > 0))) {
    stop("Fixed eps requires one active target and the auto solver.")
  }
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
    tkl_loss(
      par,
      O,
      V,
      W,
      1 - mod$h2,
      df,
      target_rmsea,
      target_cfi,
      weights,
      ctrl$WmaxLoading,
      ctrl$NWmaxLoading,
      if (auto) 0 else ctrl$penalty,
      details,
      if (fit == "refit") mod
    )
  }
  if (exact) {
    W[] <- 1
    out <- loss(
      c(0, if (is.null(ctrl$eps)) ctrl$eps_bounds[1] else ctrl$eps),
      TRUE
    )
    return(out)
  }

  lower <- c(ctrl$v_bounds[1], ctrl$eps_bounds[1])
  upper <- c(ctrl$v_bounds[2], ctrl$eps_bounds[2])
  # Positive residual variance protects against rank loss even at eps = 1.
  upper[1] <- min(upper[1], 1 - 1e-10)
  if (lower[1] >= upper[1]) {
    stop("No numerically safe v within v_bounds.")
  }
  start <- function() stats::runif(2, lower, upper)
  initial <- if (auto) (lower + upper) / 2 else start()
  if (!is.null(ctrl$v_start)) {
    initial[1] <- ctrl$v_start
  }
  if (!is.null(ctrl$eps_start)) {
    initial[2] <- ctrl$eps_start
  }
  if (any(initial < lower | initial > upper)) {
    stop("Starting value outside safe bounds.")
  }
  attempts <- if (auto && !is.null(ctrl$WmaxLoading)) ctrl$max_tries else 1L
  for (attempt in seq_len(attempts)) {
    W <- MASS::mvrnorm(p, rep(0, ctrl$NMinorFac), diag(ctrl$NMinorFac))
    par <- if (auto) {
      solve_tkl(
        loss,
        lower,
        upper,
        initial,
        ctrl,
        weights,
        target_rmsea,
        target_cfi,
        fit
      )
    } else {
      tkl_search(loss, initial, start, lower, upper, ctrl)
    }
    if (!all(is.finite(par)) || any(par < lower | par > upper)) {
      stop("Solver returned parameters outside bounds.")
    }
    out <- loss(par, TRUE)
    if (!loading_violation(out$W, ctrl$WmaxLoading, ctrl$NWmaxLoading)) {
      break
    }
    if (attempt == attempts) {
      stop(errorCondition(
        sprintf(
          "Loading constraint search exhausted after %d rejected draws.",
          attempts
        ),
        attempts = attempts,
        class = "loading_exhausted"
      ))
    }
  }
  tol <- if (!auto) {
    .001
  } else if (fit == "fixed") {
    1e-6
  } else {
    1e-5
  }
  met <- c(
    rmsea = weights[1] == 0 || abs(out$rmsea - target_rmsea) <= tol,
    cfi = weights[2] == 0 || abs(out$cfi - target_cfi) <= tol
  )
  attr(out, "diagnostics") <- list(
    fit = fit,
    rejected = attempt - 1L,
    target_met = met[weights > 0],
    tolerance = tol
  )
  if (!all(met)) {
    warning(warningCondition(
      "TKL missed an active target. Search exhausted for this draw. Check rmsea and cfi.",
      class = "tkl_target_missed"
    ))
  }
  out
}

tkl_options <- function(x) {
  opts <- list(
    weights = c(1, 1),
    v_start = NULL,
    eps_start = NULL,
    v_bounds = c(.001, 1),
    eps_bounds = c(0, 1),
    NMinorFac = 50,
    WmaxLoading = NULL,
    NWmaxLoading = 2,
    debug = FALSE,
    penalty = 1e6,
    optim_type = "auto",
    eps = NULL,
    max_tries = 100,
    factr = 1e6,
    maxit = 5000,
    ncores = FALSE
  )
  if (
    !is.list(x) ||
      (length(x) && is.null(names(x))) ||
      anyDuplicated(names(x)) ||
      !all(names(x) %in% names(opts))
  ) {
    stop("Use unique, known names in tkl_ctrl.")
  }
  opts[names(x)] <- x
  for (name in c("v_bounds", "eps_bounds")) {
    b <- opts[[name]]
    if (
      !is.numeric(b) ||
        length(b) != 2 ||
        !all(is.finite(b)) ||
        b[1] < 0 ||
        b[2] > 1 ||
        b[1] >= b[2]
    ) {
      stop(name, " must have two increasing bounds in [0, 1].")
    }
  }
  if (!is.null(opts$eps)) {
    check_number(opts$eps, "eps", opts$eps_bounds[1], opts$eps_bounds[2])
  }
  for (name in c("v_start", "eps_start")) {
    b <- opts[[sub("start", "bounds", name)]]
    if (!is.null(opts[[name]])) check_number(opts[[name]], name, b[1], b[2])
  }
  for (name in c("NMinorFac", "maxit", "max_tries")) {
    check_number(opts[[name]], name, 1, integer = TRUE)
  }
  check_number(opts$NWmaxLoading, "NWmaxLoading", 0, integer = TRUE)
  if (!is.null(opts$WmaxLoading)) {
    check_number(opts$WmaxLoading, "WmaxLoading", .Machine$double.xmin)
  }
  check_number(opts$penalty, "penalty", 0)
  check_number(opts$factr, "factr", 0)
  if (!isTRUE(opts$debug) && !isFALSE(opts$debug)) {
    stop("Invalid debug.")
  }
  if (!isTRUE(opts$ncores) && !isFALSE(opts$ncores)) {
    check_number(opts$ncores, "ncores", 1, integer = TRUE)
  }
  if (
    length(opts$optim_type) != 1L ||
      !is.character(opts$optim_type) ||
      !opts$optim_type %in% c("auto", "optim", "ga")
  ) {
    stop("Invalid optim_type.")
  }
  opts
}

tkl_search <- function(
  loss,
  initial,
  start,
  lower,
  upper,
  ctrl,
  optimizer = stats::optim
) {
  if (ctrl$optim_type == "optim") {
    control <- list(factr = ctrl$factr, maxit = ctrl$maxit)
    if (ctrl$debug) {
      control <- c(control, list(trace = 5, REPORT = 1))
    }
    for (attempt in seq_len(ctrl$max_tries)) {
      par <- if (attempt == 1) initial else start()
      opt <- tryCatch(
        optimizer(
          par,
          loss,
          method = "L-BFGS-B",
          lower = lower,
          upper = upper,
          control = control
        ),
        error = function(e) NULL
      )
      if (!is.null(opt) && opt$convergence == 0) return(opt$par)
    }
    warning("optim() failed to converge, using ga() instead.", call. = FALSE)
  }
  ga <- GA::ga(
    type = "real-valued",
    fitness = function(x) -loss(x),
    lower = lower,
    upper = upper,
    popSize = 50,
    maxiter = 1000,
    run = 100,
    parallel = ctrl$ncores,
    monitor = FALSE
  )
  ga@solution[1, ]
}
