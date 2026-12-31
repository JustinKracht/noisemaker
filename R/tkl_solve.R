# The same random direction is used throughout a search. For fixed epsilon
# S(v) is affine in v, so the fixed ML discrepancy is convex with minimum at 0.
single_target <- function(score, lo, hi, scan, maxit) {
  grid <- seq(lo, hi, length.out = if (scan) 17L else 2L)
  residual <- vapply(grid, score, numeric(1))
  valid <- is.finite(residual)
  if (!any(valid)) {
    stop("No valid fit evaluations in the search interval.")
  }
  best <- which.min(abs(residual))
  for (j in seq_len(length(grid) - 1L)) {
    if (valid[j] && valid[j + 1] && residual[j] * residual[j + 1] <= 0) {
      root <- stats::uniroot(
        score,
        grid[j + 0:1],
        f.lower = residual[j],
        f.upper = residual[j + 1],
        tol = 1e-10,
        maxiter = maxit,
        check.conv = TRUE
      )
      return(root$root)
    }
  }
  grid[best]
}

joint_target <- function(loss, lower, upper, initial, maxit) {
  # Stable ordering breaks ties by lower epsilon and then lower v.
  # A failed refit excludes that candidate. The selected point is
  # evaluated again with full diagnostics before it can be returned.
  objective <- function(x) tryCatch(loss(x), error = function(e) 1e20)
  grid <- expand.grid(
    v = seq(lower[1], upper[1], length.out = 5),
    eps = seq(lower[2], upper[2], length.out = 5)
  )
  candidates <- rbind(as.matrix(grid), initial)
  values <- apply(candidates, 1, objective)
  for (i in order(values)[1:3]) {
    opt <- stats::nlminb(
      candidates[i, ],
      objective,
      lower = lower,
      upper = upper,
      control = list(iter.max = maxit, rel.tol = 1e-14, x.tol = 1e-11)
    )
    candidates <- rbind(candidates, opt$par)
    values <- c(values, opt$objective)
  }
  unname(candidates[which.min(values), ])
}

solve_tkl <- function(loss, lower, upper, initial, ctrl, weights, r, cfi, fit) {
  eps <- ctrl$eps
  if (is.null(eps)) {
    eps <- max(lower[2], min(.2, upper[2]))
  }
  score <- function(v) {
    x <- tryCatch(loss(c(v, eps), TRUE), error = function(e) NULL)
    if (is.null(x)) {
      return(NA_real_)
    }
    if (weights[1] > 0) x$rmsea - r else x$cfi - cfi
  }
  v <- single_target(
    score,
    lower[1],
    upper[1],
    fit == "refit" || weights[2] > 0,
    ctrl$maxit
  )
  if (all(weights > 0)) {
    # Include an RMSEA-matched starting point for narrow solution valleys.
    return(joint_target(
      loss,
      lower,
      upper,
      rbind(initial, c(v, eps)),
      ctrl$maxit
    ))
  }
  c(v, eps)
}

check_fit <- function(fit) {
  if (!identical(fit, "fixed") && !identical(fit, "refit")) {
    stop("fit must be 'fixed' or 'refit'.")
  }
}
