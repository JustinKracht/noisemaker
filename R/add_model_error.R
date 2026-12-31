#' Generate one or more population correlation matrices with model error
#'
#' @param mod A [cfa_model()] for projected TKL, [fa_model()], loading matrix or model accepted by [as_fa_model()].
#' @param method A [method_tkl()], [method_projected_tkl()], [method_cb()] or [method_wb()] specification.
#' @param rmsea,cfi Requested indices. Supply at least one. Only TKL supports
#'   CFI. Joint targets require a free epsilon. WB targets a distribution median.
#' @param n Positive integer number of draws.
#' @param fit Use `"fixed"` (default) or `"refit"` for ML targeting under the specified CFA or EFA.
#' @param on_error Use `"stop"` to stop at the first unsuccessful draw or
#'   `"keep"` to retain its index, an NA matrix and the failure reason.
#'   Configuration and calibration errors always stop the call.
#' @details Use `set.seed()` before generation. WB calibration consumes random
#'   draws once per call unless supplied through [method_wb()]. The resolved
#'   method, including its calibration, is available as `x$method`.
#'   A TKL result that misses an active tolerance counts as a failed draw.
#' @return A `noisy_cor` object with a p by p by n array, the population
#'   model, resolved method, settings, call and one [fit_indices()] row per
#'   requested draw. Use `x[[i]]` for one matrix, `as.array(x)` for all
#'   matrices and `as.matrix(x)` for a single-draw result.
#' @examples
#' set.seed(42)
#' mod <- fa_model(matrix(.6, 6, 1))
#' x <- add_model_error(mod, method_tkl(), rmsea = .05, n = 3)
#' fit_indices(x)
#' x[[1]]
#' @export
add_model_error <- function(
  mod,
  method,
  rmsea = NULL,
  cfi = NULL,
  n = 1L,
  fit = "fixed",
  on_error = "stop"
) {
  spec <- prepare_generation(mod, method, rmsea, cfi, n, fit, on_error)
  generate_chunk(spec, seq_len(n), match.call())
}

prepare_generation <- function(mod, method, rmsea, cfi, n, fit, on_error) {
  check_number(n, "n", 1, integer = TRUE)
  check_fit(fit)
  check_targets(rmsea, cfi)
  if (!identical(on_error, "stop") && !identical(on_error, "keep")) {
    stop("on_error must be 'stop' or 'keep'.")
  }
  if (
    !inherits(method, "noise_method") ||
      !method$name %in% c("TKL", "WB", "CB", "Projected TKL")
  ) {
    stop(
      "Supply method_tkl(), method_projected_tkl(), method_cb() or method_wb()."
    )
  }
  cfa <- inherits(mod, "cfa_model")
  if (cfa && method$name != "Projected TKL") {
    stop("CFA requires method_projected_tkl().")
  }
  if (!cfa) {
    mod <- as_fa_model(mod)
  }
  if (!is.null(cfi) && method$name != "TKL") {
    stop("Only method_tkl() supports CFI.")
  }
  if (method$name == "TKL") {
    ctrl <- method$control
    bounds <- tkl_options(ctrl)$v_bounds
    if (bounds[1] >= 1 - 1e-10) {
      stop("No numerically safe v within v_bounds.")
    }
    if (!is.null(rmsea) && !is.null(cfi)) {
      if (!is.null(ctrl$eps)) {
        stop("Joint targets require free epsilon.")
      }
      if (xor(rmsea == 0, cfi == 1)) stop("Inconsistent perfect-fit targets.")
    }
    if (
      (isTRUE(rmsea == 0) || isTRUE(cfi == 1)) &&
        !is.null(ctrl$v_bounds) &&
        ctrl$v_bounds[1] > 0
    ) {
      stop("Perfect fit requires v_bounds to include zero.")
    }
  }
  if (method$name == "WB") {
    if (!is.null(method$calibration)) {
      check_calibration(method$calibration, mod, rmsea, fit)
    } else if (rmsea > 0) {
      method$calibration <- calibrate_wb(
        mod,
        rmsea,
        fit,
        method$pilot,
        method$max_pilot
      )
    }
  }
  projection <- if (method$name == "CB" && rmsea > 0) cb_projection(mod, fit)
  if (method$name == "Projected TKL" && rmsea > 0) {
    warn_drift(mod, rmsea)
    projection <- if (cfa) {
      cfa_projection(mod)
    } else {
      cb_projection(mod, "refit", fisher = TRUE)
    }
  }
  list(
    model = mod,
    method = method,
    rmsea = rmsea,
    cfi = cfi,
    projection = projection,
    fit = fit,
    on_error = on_error,
    n = n
  )
}

generate_draw <- function(spec) {
  if (spec$method$name == "Projected TKL") {
    return(projected_tkl_sample(spec))
  }
  if (!is.null(spec$projection)) {
    return(cb_sample(
      spec$model,
      spec$rmsea,
      spec$fit,
      spec$model$df,
      spec$projection
    ))
  }
  noisemaker(
    spec$model,
    spec$method$name,
    spec$rmsea,
    spec$cfi,
    spec$method$control,
    spec$method$calibration,
    spec$fit
  )
}

generate_chunk <- function(spec, ids, call) {
  model <- spec$model
  method <- spec$method
  p <- nrow(model$Rpop)
  n <- length(ids)
  labels <- rownames(model$Rpop)
  sigma <- array(NA_real_, c(p, p, n), dimnames = list(labels, labels, NULL))
  fields <- c("rmsea", "cfi", "v", "eps", "m")
  values <- matrix(NA_real_, n, length(fields), dimnames = list(NULL, fields))
  attempts <- rep(1L, n)
  reasons <- rep(NA_character_, n)
  for (j in seq_along(ids)) {
    draw <- tryCatch(
      withCallingHandlers(
        generate_draw(spec),
        tkl_target_missed = function(w) invokeRestart("muffleWarning")
      ),
      error = identity
    )
    reason <- NULL
    if (inherits(draw, "error")) {
      reason <- conditionMessage(draw)
      if (inherits(draw, "loading_exhausted")) attempts[j] <- draw$attempts
    } else {
      solver <- attr(draw, "diagnostics")$solver
      if (!is.null(solver)) {
        attempts[j] <- solver$rejected + 1L
        missed <- names(solver$target_met)[!solver$target_met]
        if (length(missed)) {
          reason <- paste("Missed target", paste(missed, collapse = ", "))
        }
      }
      values[j, ] <- unlist(draw[fields], use.names = FALSE)
    }
    if (!is.null(reason)) {
      if (spec$on_error == "stop") {
        stop(
          sprintf("%s draw %d failed. %s", method$name, ids[j], reason),
          call. = FALSE
        )
      }
      reasons[j] <- reason
    } else {
      sigma[,, j] <- draw$Sigma
    }
  }
  rows <- data.frame(
    .draw = ids,
    method = method$name,
    fit = spec$fit,
    df = model$df,
    target_rmsea = if (is.null(spec$rmsea)) NA_real_ else spec$rmsea,
    target_cfi = if (is.null(spec$cfi)) NA_real_ else spec$cfi,
    values,
    attempts = attempts,
    converged = is.na(reasons),
    reason = reasons
  )
  structure(
    list(
      sigma = sigma,
      model = model,
      method = method,
      settings = spec[c("rmsea", "cfi", "fit", "on_error", "n")],
      fit = rows,
      call = call
    ),
    class = "noisy_cor"
  )
}

warn_drift <- function(mod, rmsea) {
  baseline <- -2 * sum(log(diag(chol(mod$Rpop))))
  if (mod$df * rmsea^2 > .3 * baseline) {
    warning(
      "Target discrepancy exceeds 30% of the generating independence discrepancy. ",
      "This exploratory threshold flags possible refit drift. Check fit = 'refit'.",
      call. = FALSE
    )
  }
}
