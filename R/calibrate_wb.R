# Expected fixed covariance discrepancy, used only to initialize the search.
wb_expected <- function(p, m) {
  p *
    (p + 1) /
    (m - p - 1) +
    sum(digamma((m + 1 - seq_len(p)) / 2) - log(m / 2))
}

wb_initial <- function(p, df, target, fit) {
  if (fit == "refit") {
    return(max(p + 2, 1 / target^2))
  }
  goal <- df * target^2
  upper <- p + 2 + p * (p + 1) / goal
  # Near machine precision avoid subtracting nearly equal log terms.
  if (goal < 1e-7) {
    return(p * (p + 1) / (2 * goal))
  }
  stats::uniroot(
    function(m) wb_expected(p, m) - goal,
    c(p + 1.0001, upper)
  )$root
}

median_interval <- function(x) {
  n <- length(x)
  i <- max(1, stats::qbinom(.025, n, .5))
  sort(x)[c(i, n + 1 - i)]
}

#' Calibrate the median RMSEA of Wu and Browne correlation draws
#'
#' @param mod An [fa_model()], simFA object or list with loadings, Phi and Rpop.
#' @param target_rmsea A positive target for the distribution median.
#' @param fit Use `"fixed"` or `"refit"` for ML EFA scoring.
#' @param pilot Initial pilot size. Each subsequent round doubles this size.
#' @param max_pilot Largest pilot round, excluding earlier rounds.
#' @return A reusable calibration for `wb_mod`. The history records precision,
#'   draw counts, medians and approximate 95 percent order-statistic intervals
#'   for each pilot. The intervals guide pilot allocation. Use independent
#'   validation draws to assess the final precision.
#' @details Calibration targets the median after conversion to correlations.
#'   The search stops after a correction when the median is within one percent
#'   and the interval width is at most three percent of the target, or at
#'   the pilot limit. At the limit one final precision correction is applied.
#'   Check the pilot history for uncertainty. Calibration consumes random draws.
#' @examples
#' set.seed(42)
#' mod <- fa_model(matrix(.6, 6, 1))
#' calibration <- calibrate_wb(mod, target_rmsea = .05)
#' calibration$history
#' wb(mod, target_rmsea = .05, wb_mod = calibration)$m
#' @export
calibrate_wb <- function(
  mod,
  target_rmsea,
  fit = "fixed",
  pilot = 128L,
  max_pilot = 4096L
) {
  check_fit(fit)
  mod <- check_model(mod)
  check_number(target_rmsea, "target_rmsea", sqrt(.Machine$double.eps), 1)
  check_number(pilot, "pilot", 16, integer = TRUE)
  check_number(max_pilot, "max_pilot", pilot, integer = TRUE)
  V <- chol(mod$Rpop)
  p <- nrow(V)
  k <- ncol(mod$loadings)
  df <- efa_df(p, k)
  m <- wb_initial(p, df, target_rmsea, fit)
  history <- list()
  repeat {
    scores <- replicate(pilot, {
      S <- stats::cov2cor(iw_draw(V, m))
      if (fit == "fixed") {
        fit_values(chol(S), V, df)$rmsea
      } else {
        evaluate_fit(mod, S, "refit")$rmsea
      }
    })
    interval <- median_interval(scores)
    observed <- stats::median(scores)
    history[[length(history) + 1L]] <- data.frame(
      m = m,
      n = pilot,
      median = observed,
      lower = interval[1],
      upper = interval[2]
    )
    ratio <- observed / target_rmsea
    if (
      length(history) > 1 &&
        abs(ratio - 1) <= .01 &&
        diff(interval) <= .03 * target_rmsea
    ) {
      break
    }
    # Correct on the scale of excess degrees of freedom. This keeps
    # the Bartlett degrees positive when the requested error is large.
    m <- p - 1 + (m - p + 1) * ratio^2
    if (!is.finite(m) || m < p) {
      stop("WB target exceeds the supported precision range.")
    }
    if (pilot == max_pilot) {
      break
    }
    pilot <- min(2 * pilot, max_pilot)
  }
  structure(
    list(
      m = m,
      omega = mod$Rpop,
      k = k,
      target = target_rmsea,
      fit = fit,
      history = do.call(rbind, history)
    ),
    class = "wb_calibration"
  )
}
