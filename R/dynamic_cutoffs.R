#' Estimate dynamic fit cutoffs and power for projected TKL
#'
#' @param mod A [cfa_model()], [fa_model()] or loading matrix.
#' @param n Sample size, greater than the number of indicators.
#' @param rmsea Positive population RMSEA under misspecification.
#' @param eps Vector of projected TKL concentrations for simulation.
#' @param reps Number of replications per condition.
#' @param engine Use normal sample covariance simulation or an experimental
#'   independent noncentral chi-square approximation.
#' @param alpha Upper RMSEA and lower CFI tail probability under correct fit.
#' @param min_power Suppress recommended cutoffs below this estimated power.
#' @param n_minor Number of provisional minor factors.
#' @details Set the seed before use. Simulation uses normal ML with an estimated
#' mean, drawing sample covariances from a Wishart distribution. Each alternative
#' replication uses a fresh population checked by ML refit. Failed replications
#' are excluded and counted. Power is conditional on successful draws and fits.
#' The approximation assumes an independent baseline increment with degrees of
#' freedom equal to baseline df minus model df and noncentrality equal to
#' sample size times the generating independence discrepancy. It cannot
#' distinguish error shapes or detect changes of optimum. Use simulation
#' to check it. Neither engine implements published 3DFI calibration.
#' @return Rows by index and concentration with null quantile, power,
#' cutoff (NA below min_power), and numbers of successful and failed
#' replications. Approximate results have NA concentration.
#' @examples
#' set.seed(42)
#' dynamic_cutoffs(matrix(.6, 8), 300, .05, engine = "approx", reps = 1000)
#' @export
dynamic_cutoffs <- function(
  mod,
  n,
  rmsea,
  eps = c(0, .2, .5),
  reps = 250L,
  engine = c("simulate", "approx"),
  alpha = .05,
  min_power = .5,
  n_minor = 50L
) {
  engine <- match.arg(engine)
  if (!inherits(mod, "cfa_model")) {
    mod <- as_fa_model(mod)
  }
  p <- nrow(mod$Rpop)
  check_number(n, "n", p + 1, integer = TRUE)
  check_number(reps, "reps", 2, integer = TRUE)
  check_number(rmsea, "rmsea", .Machine$double.eps, 1)
  check_number(alpha, "alpha", .Machine$double.eps, .5)
  check_number(min_power, "min_power", 0, 1)
  if (!is.numeric(eps) || !length(eps)) {
    stop("Supply numeric eps values.")
  }
  methods <- lapply(eps, method_projected_tkl, n_minor = n_minor)
  df <- mod$df
  db <- choose(p, 2)
  fb <- -2 * sum(log(diag(chol(mod$Rpop))))
  if (engine == "approx") {
    if (db <= df) {
      stop("Approximation requires baseline df greater than model df.")
    }
    warn_drift(mod, rmsea)
    eps <- NA_real_
  }
  sample_scores <- function(spec = NULL) {
    if (engine == "approx") {
      nc <- if (is.null(spec)) 0 else n * df * rmsea^2
      target <- stats::rchisq(reps, df, ncp = nc)
      baseline <- target + stats::rchisq(reps, db - df, ncp = n * fb)
      return(sample_indices(target, baseline, n, df, db))
    }
    t(replicate(
      reps,
      tryCatch(
        {
          S <- if (is.null(spec)) mod$Rpop else generate_draw(spec)$Sigma
          A <- stats::rWishart(1, n - 1, S)[,, 1] / n
          dimnames(A) <- dimnames(S)
          if (inherits(mod, "cfa_model")) {
            fit <- fit_cfa(mod$args, A, n)
            O <- lavaan::lavInspect(fit, "cov.ov")
          } else {
            A <- stats::cov2cor(A)
            fit <- refit_efa(A, ncol(mod$loadings), 1 - mod$h2)
            O <- tcrossprod(unclass(fit$loadings)) + diag(fit$uniquenesses)
          }
          target <- n * ml_discrepancy(chol(A), chol(O))
          baseline <- n * (sum(log(diag(A))) - 2 * sum(log(diag(chol(A)))))
          as.numeric(sample_indices(target, baseline, n, df, db))
        },
        error = function(e) c(NA_real_, NA_real_)
      )
    ))
  }
  null <- sample_scores()
  valid <- stats::complete.cases(null)
  if (!any(valid)) {
    stop("All correct-model fits failed.")
  }
  cut <- c(
    stats::quantile(null[valid, 1], 1 - alpha, names = FALSE),
    stats::quantile(null[valid, 2], alpha, names = FALSE)
  )
  do.call(
    rbind,
    lapply(seq_along(eps), function(i) {
      spec <- if (engine == "approx") {
        TRUE
      } else {
        prepare_generation(mod, methods[[i]], rmsea, NULL, 1L, "refit", "keep")
      }
      alt <- sample_scores(spec)
      ok <- stats::complete.cases(alt)
      power <- if (any(ok)) {
        c(mean(alt[ok, 1] > cut[1]), mean(alt[ok, 2] < cut[2]))
      } else {
        NA_real_
      }
      data.frame(
        engine,
        n,
        rmsea,
        eps = eps[i],
        index = c("RMSEA", "CFI"),
        quantile = cut,
        power,
        cutoff = ifelse(power >= min_power, cut, NA_real_),
        null_ok = sum(valid),
        null_failed = sum(!valid),
        alt_ok = sum(ok),
        alt_failed = sum(!ok)
      )
    })
  )
}

sample_indices <- function(target, baseline, n, df, db) {
  excess <- pmax(target - df, 0)
  denom <- pmax(excess, baseline - db)
  cbind(sqrt(excess / (n * df)), ifelse(denom > 0, 1 - excess / denom, 1))
}
