test_that("projected TKL preserves EFA stationarity and fixed fit", {
  L <- kronecker(diag(3), matrix(.6, 5))
  m <- fa_model(L, .7 * diag(3) + .3)
  P <- solve(m$Rpop)
  set.seed(42)
  for (eps in c(0, .2, .5)) {
    x <- add_model_error(m, method_projected_tkl(eps), .05, n = 3)
    for (i in 1:3) {
      S <- x[[i]]
      G <- P %*% (S - m$Rpop) %*% P
      expect_lt(max(abs(c(diag(G), G %*% L))), 1e-10)
      expect_equal(unname(diag(S)), rep(1, 15))
      expect_equal(evaluate_fit(m, S)$rmsea, .05, tolerance = 1e-7)
      expect_equal(evaluate_fit(m, S, "refit")$rmsea, .05, tolerance = 1e-6)
    }
  }
})

test_that("projected TKL respects controls, zero and streaming", {
  m <- fa_model(matrix(.6, 8))
  method <- method_projected_tkl(.3, 10)
  expect_error(method_projected_tkl(1.1), "eps")
  expect_error(method_projected_tkl(n_minor = 0), "n_minor")
  expect_error(add_model_error(m, method, cfi = .9), "CFI")
  expect_equal(add_model_error(m, method, 0)[[1]], m$Rpop)
  set.seed(19)
  x <- add_model_error(m, method, .03, n = 3, fit = "refit")
  set.seed(19)
  walk_model_error(
    m,
    method,
    .03,
    n = 3,
    fit = "refit",
    chunk_size = 1,
    callback = function(z) expect_equal(z[[1]], x[[z$fit$.draw]])
  )
  expect_true(all(x$fit$eps == .3 & is.na(x$fit$v)))
})

test_that("projected TKL reports a failed zero target after scoring", {
  m <- fa_model(matrix(.6, 8))
  local_mocked_bindings(evaluate_fit = function(...) list(rmsea = .01))
  x <- add_model_error(
    m,
    method_projected_tkl(),
    0,
    fit = "refit",
    on_error = "keep"
  )
  expect_false(x$fit$converged)
  expect_match(x$fit$reason, "missed zero RMSEA")
  expect_true(all(is.na(x[[1]])))
})

test_that("projected TKL rejects a direction entirely in the model tangent", {
  m <- fa_model(matrix(.6, 8))
  # A minor factor with the same loadings on all items contributes the
  # equicorrelation direction, which the EFA tangent already contains.
  local_mocked_bindings(rnorm = function(n) rep(1, n), .package = "stats")
  expect_error(
    add_model_error(m, method_projected_tkl(n_minor = 1), .05),
    "No usable TKL direction remains"
  )
})
