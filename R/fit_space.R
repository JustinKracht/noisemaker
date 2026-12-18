# The ML discrepancy is strictly convex in S. To extremize tr(P S) on
# F(S) <= f, diag(S) = 1, the Lagrange equations give
# S^-1 = P + t P + diag(d). Positive t minimizes the trace (max CFI).
# For fixed t, solve diag(S) = 1 by damped Newton on sum(d) - logdet(B),
# where B = S^-1. Its Hessian is S * S (elementwise product).
space_matrix <- function(B) {
  for (iter in seq_len(100)) {
    S <- chol2inv(chol(B))
    g <- diag(S) - 1
    if (max(abs(g)) < 1e-11) {
      return(B)
    }
    step <- solve(S * S, g)
    # Bound the step in the local Hessian norm to preserve definiteness.
    diag(B) <- diag(B) + step / (1 + sqrt(sum(g * step)))
  }
  stop("Could not resolve the fit-space boundary at this model and RMSEA.")
}

space_limits <- function(mod, r) {
  V <- chol(mod$Rpop)
  P <- chol2inv(V)
  off <- P
  diag(off) <- 0
  scale <- max(abs(off))
  if (scale == 0) stop("CFI comparisons require a non-independence model.")
  off <- off / scale
  endpoint <- function(sign) {
    upper <- scale
    # Start each solve from a positive definite precision with the same
    # off-diagonals. Interpolate toward I or scale a previous solution.
    cache <- list(diag(P), rep(1, nrow(P)))
    coefficients <- c(scale, 0)
    at <- function(t) {
      a <- scale + sign * t
      j <- which.min(abs(coefficients - a))
      B <- a * off
      if (coefficients[j] == a) {
        diag(B) <- cache[[j]]
      } else {
        if (a * coefficients[j] > 0) {
          ratio <- a / coefficients[j]
          diag(B) <- ratio * cache[[j]]
          if (ratio < 1) diag(B) <- diag(B) + (1 - ratio)
        } else {
          diag(B) <- 1 + rowSums(abs(B))
        }
        B <- space_matrix(B)
        cache[[length(cache) + 1L]] <<- diag(B)
        coefficients <<- c(coefficients, a)
      }
      S <- chol2inv(chol(B))
      diag(S) <- 1
      S
    }
    discrepancy <- function(t) ml_discrepancy(chol(at(t)), V)
    bound <- function(x) {
      if (x == 0) return(1)
      f <- mod$df * x^2
      while (discrepancy(upper) < f) {
        upper <<- upper * 2
      }
      t <- stats::uniroot(function(t) discrepancy(t) - f, c(0, upper),
                          f.lower = -f, tol = 1e-12, check.conv = TRUE)$root
      S <- at(t)
      # Independence has undefined CFI. Its limiting lower bound is -Inf.
      baseline <- ml_discrepancy(chol(S), diag(nrow(S)))
      if (baseline < 1e-24) return(-Inf)
      1 - f / baseline
    }
    values <- vapply(r, function(x) {
      tryCatch(bound(x), error = function(e) NA_real_)
    }, numeric(1))
    if (anyNA(values)) {
      warning("Numerically unresolved CFI ", if (sign > 0) "maximum" else "minimum",
              " at RMSEA ", paste(r[is.na(values)], collapse = ", "), ". Returning NA.")
    }
    values
  }
  data.frame(rmsea = r, cfi_min = endpoint(-1), cfi_max = endpoint(1))
}

#' Which population RMSEA and CFI values can occur together?
#'
#' @param mod A [fa_model()], loading matrix, [cfa_model()] or model accepted
#'   by [as_fa_model()]. A loading matrix uses EFA degrees of freedom.
#' @param rmsea Population RMSEA values between zero and one.
#' @param cfi CFI cutoffs greater than zero and at most one.
#' @param x A result from fit_space().
#' @param draws Optional fixed-score [add_model_error()] result for the same
#'   model. Only successful draws are shown.
#' @param ylim CFI range displayed. Negative CFI is possible under fixed scoring.
#' @param ... Additional labels passed to [ggplot2::labs()].
#' @details The limits cover all positive definite correlation matrices scored
#' against the **fixed** model using population normal ML. They are numerical
#' extrema, not predictions for a particular generator, sample or refit.
#' At a given discrepancy, CFI increases as the trace of the model precision
#' times the population matrix decreases. The bounds solve these two trace
#' optimization problems subject to the discrepancy and unit diagonal.
#' An independence model has no informative CFI comparison. A lower limit
#' of minus infinity indicates that the independence matrix lies on the
#' discrepancy surface and CFI is undefined at that matrix.
#'
#' The projected TKL reference is kappa / (kappa + RMSEA squared), where
#' kappa is minus the log determinant of the model correlation matrix divided
#' by model degrees of freedom. This requires zero trace of model precision
#' times error. A refit may change the optimum. The stricter cutoff is the
#' one permitting less RMSEA along this reference. The cutoffs are examples,
#' not recommendations. Pair checks use absolute tolerance 1e-8.
#' @return fit_space() returns a fit_space list with model, kappa, curve
#'   (fixed CFI limits and projected reference), and cutoffs (the largest
#'   projected RMSEA meeting each CFI). check_fit_pair() returns a data frame
#'   with one row per pair. Scalars are recycled. fixed_possible concerns
#'   exact scores, projected_match tests agreement with the projected curve,
#'   and stricter compares inequality rules on the reference. Unresolved
#'   numerical extrema are NA with a warning. At least three items are required.
#'   Both plot() and [ggplot2::autoplot()] return a ggplot object that
#'   can be customized with additional layers or saved with [ggplot2::ggsave()].
#' @examples
#' m <- fa_model(matrix(.6, 8))
#' check_fit_pair(m, c(.05, .08), .95)
#' space <- fit_space(m)
#' space$cutoffs
#' plot(space) + ggplot2::labs(title = "Eight indicators")
#' @export
fit_space <- function(mod, rmsea = c(0, .025, .05, .06, .08, .10, .12),
                      cfi = c(.95, .90)) {
  if (!inherits(mod, "cfa_model")) mod <- as_fa_model(mod)
  if (!is.numeric(rmsea) || !length(rmsea) || any(!is.finite(rmsea)) ||
      any(rmsea < 0 | rmsea > 1)) stop("Supply finite rmsea values in [0, 1].")
  if (!is.numeric(cfi) || !length(cfi) || any(!is.finite(cfi)) ||
      any(cfi <= 0 | cfi > 1)) stop("Supply finite cfi values in (0, 1].")
  if (nrow(mod$Rpop) < 3) stop("At least three indicators are required.")
  k <- -2 * sum(log(diag(chol(mod$Rpop)))) / mod$df
  if (k <= 0) stop("CFI comparisons require a non-independence model.")
  curve <- space_limits(mod, sort(unique(rmsea)))
  curve$projected_cfi <- k / (k + curve$rmsea^2)
  cutoffs <- data.frame(cfi, projected_rmsea = sqrt(k * (1 - cfi) / cfi))
  structure(list(model = mod, kappa = k, curve = curve, cutoffs = cutoffs),
            class = "fit_space")
}

#' @rdname fit_space
#' @export
check_fit_pair <- function(mod, rmsea = .06, cfi = .95) {
  if (length(rmsea) != length(cfi) && min(length(rmsea), length(cfi)) != 1L) {
    stop("Supply one cutoff or equal numbers of rmsea and cfi values.")
  }
  x <- fit_space(mod, rmsea, cfi)
  pairs <- data.frame(rmsea, cfi)
  a <- x$curve[match(pairs$rmsea, x$curve$rmsea), ]
  b <- x$cutoffs$projected_rmsea[match(pairs$cfi, cfi)]
  delta <- pairs$cfi - a$projected_cfi
  data.frame(pairs, fixed_possible = pairs$cfi >= a$cfi_min - 1e-8 &
               pairs$cfi <= a$cfi_max + 1e-8,
             projected_match = abs(delta) <= 1e-8,
             cfi_min = a$cfi_min, cfi_max = a$cfi_max,
             projected_cfi = a$projected_cfi, projected_rmsea = b,
             stricter = ifelse(abs(delta) <= 1e-8, "equal",
                               ifelse(delta > 0, "CFI", "RMSEA")))
}

#' @export
print.fit_space <- function(x, ...) {
  cat(sprintf("Fixed population ML | %s | %d df | kappa = %.5g\n",
              toupper(x$model$analysis), x$model$df, x$kappa))
  print(x$curve, row.names = FALSE, digits = 4)
  cat("\nMaximum RMSEA meeting each CFI cutoff on the projected TKL curve\n")
  print(x$cutoffs, row.names = FALSE, digits = 4)
  invisible(x)
}

#' @rdname fit_space
#' @export
plot.fit_space <- function(x, draws = NULL, ylim = NULL, ...) {
  ggplot2::autoplot(x, draws = draws, ylim = ylim, ...)
}

#' @rdname fit_space
#' @param object A result from fit_space().
#' @importFrom ggplot2 autoplot
#' @importFrom rlang .data
#' @export
autoplot.fit_space <- function(object, draws = NULL, ylim = NULL, ...) {
  x <- object
  mod <- x$model
  points <- NULL
  if (!is.null(draws)) {
    if (!inherits(draws, "noisy_cor") || draws$settings$fit != "fixed" ||
        draws$model$df != mod$df ||
        !isTRUE(all.equal(draws$model$Rpop, mod$Rpop))) {
      stop("Supply fixed-score draws for the same population model.")
    }
    rows <- fit_indices(draws)
    points <- rows[rows$converged & is.finite(rows$cfi), ]
  }
  right <- max(.01, x$curve$rmsea, points$rmsea)
  grid <- sort(unique(c(seq(0, right, length.out = 61), x$curve$rmsea)))
  a <- space_limits(mod, grid)
  ref <- x$kappa / (x$kappa + grid^2)
  if (anyNA(a)) stop("Choose a smaller RMSEA range for the plot.")
  if (is.null(ylim)) {
    bottom <- min(.90, ref, x$cutoffs$cfi, points$cfi)
    ylim <- c(max(0, bottom - .05), 1)
  }
  a$projected_cfi <- ref
  ink <- "#005B63"
  p <- ggplot2::ggplot(a, ggplot2::aes(x = .data$rmsea)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$cfi_min, ymax = .data$cfi_max,
                                     fill = "Fixed range")) +
    ggplot2::geom_hline(data = x$cutoffs, ggplot2::aes(yintercept = .data$cfi),
                        linetype = "dotted", colour = "#545B68") +
    ggplot2::geom_line(ggplot2::aes(y = .data$projected_cfi, colour = "Projected TKL"),
                       linewidth = 1) +
    ggplot2::geom_point(data = x$cutoffs,
                        ggplot2::aes(x = .data$projected_rmsea, y = .data$cfi),
                        shape = 21, colour = ink, fill = "white", size = 2.5) +
    ggplot2::scale_fill_manual(NULL, values = c("Fixed range" = "#C5E4E5")) +
    ggplot2::scale_colour_manual(NULL, values = c("Projected TKL" = ink)) +
    ggplot2::coord_cartesian(xlim = c(0, right), ylim = ylim, expand = FALSE) +
    ggplot2::labs(x = "Population RMSEA", y = "Population CFI") +
    ggplot2::labs(...) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "top", panel.grid.minor = ggplot2::element_blank(),
                   plot.margin = ggplot2::margin(8, 18, 8, 8))
  if (!is.null(points)) {
    p <- p + ggplot2::geom_point(data = points,
                                 ggplot2::aes(y = .data$cfi, shape = "Draws"),
                                 colour = "#A94417", alpha = .75, size = 1.8) +
      ggplot2::scale_shape_manual(NULL, values = c("Draws" = 16))
  }
  p
}
