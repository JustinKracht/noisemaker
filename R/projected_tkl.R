projected_tkl_sample <- function(spec) {
  mod <- spec$model
  method <- spec$method
  if (spec$rmsea == 0) {
    score <- evaluate_fit(mod, mod$Rpop, spec$fit)
    if (score$rmsea > 1e-6) {
      stop("Projected TKL missed zero RMSEA after scoring.")
    }
    return(list(
      Sigma = mod$Rpop,
      rmsea = score$rmsea,
      cfi = score$cfi,
      v = NA_real_,
      eps = method$eps,
      m = NA_real_
    ))
  }

  # Unit allocation sets only the direction. Scaling follows projection.
  p <- nrow(mod$Rpop)
  W <- matrix(stats::rnorm(p * method$n_minor), p)
  W <- sweep(W, 2, (1 - method$eps)^(seq_len(method$n_minor) - 1), "*")
  W <- W * sqrt((1 - mod$h2) / rowSums(W^2))
  raw <- tcrossprod(W)
  diag(raw) <- 0

  pr <- spec$projection
  V <- pr$V
  left <- forwardsolve(t(V), raw)
  white <- forwardsolve(t(V), t(left))
  x <- white[pr$ix] * pr$weight
  residual <- qr.resid(pr$basis, x)
  if (sum(residual^2) <= 1e-20 * sum(x^2)) {
    stop("No usable TKL direction remains after projection.")
  }
  H <- matrix(0, p, p)
  H[pr$ix] <- residual / pr$weight
  H[upper.tri(H)] <- t(H)[upper.tri(H)]
  E <- crossprod(V, H %*% V)
  # EFA item rescaling or explicit CFA constraints imply a zero diagonal.
  diag(E) <- 0
  result <- scale_direction(
    mod,
    spec$rmsea,
    spec$fit,
    mod$df,
    V,
    E,
    method$name
  )
  result$eps <- method$eps
  result
}
