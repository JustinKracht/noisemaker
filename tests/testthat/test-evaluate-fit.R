test_that("default scoring is fixed and leaves each generator's RNG unchanged", {
  m <- fixture(15)
  for (method in c("TKL", "CB", "WB")) {
    run <- function(...) {
      set.seed(91)
      draw <- noisemaker(m, method)
      state <- .Random.seed
      score <- evaluate_fit(m, draw$Sigma, ...)
      expect_identical(state, .Random.seed)
      expect_equal(score$rmsea, draw$rmsea)
      expect_equal(score$cfi, draw$cfi)
      expect_true(is.na(score$converged) && is.na(score$boundary))
      list(draw, score, .Random.seed)
    }
    expect_identical(run(), run(fit = "fixed"))
  }
})

test_that("refitting is explicit and does not change the generating model", {
  m <- fixture(15)
  set.seed(42)
  S <- noisemaker(m)$Sigma
  a <- evaluate_fit(m, S)
  b <- evaluate_fit(m, S, "refit")
  expect_equal(b$df, 63)
  expect_equal(b$discrepancy, b$df * b$rmsea^2)
  expect_equal(b$cfi, 1 + b$discrepancy / log(det(S)))
  expect_lt(b$rmsea, a$rmsea)
  expect_true(b$converged)
  expect_false(b$boundary)
  expect_lt(evaluate_fit(m, m$Rpop, "refit")$rmsea, 1e-6)
  expect_error(evaluate_fit(m, S, "r"), "fit")
  expect_error(evaluate_fit(m, diag(10)), "dimensions")
  expect_error(evaluate_fit(m, S * 2), "diagonal")
  expect_error(evaluate_fit(m, matrix(1, 15, 15)), "positive definite")
})

test_that("a failed start can recover but failed refits never return fixed fit", {
  m <- fixture()
  fail <- function(...) stop("failed start")
  expect_error(refit_efa(m$Rpop, 3, rep(.64, 9), fail), "failed start")
  one <- function(start, ...) {
    if (is.null(start)) {
      stop("first start failed")
    }
    stats::factanal(start = start, ...)
  }
  expect_true(refit_efa(m$Rpop, 3, rep(.5, 9), one)$converged)
  poor <- function(...) list(converged = FALSE)
  expect_error(refit_efa(m$Rpop, 3, rep(.64, 9), poor), "refit failed")
})

test_that("independent lavaan EFA agrees on the population discrepancy", {
  skip_if_not_installed("lavaan")
  m <- fixture(15)
  set.seed(42)
  for (S in list(
    tkl(m, .05)$RpopME,
    wb(m, .05, adjust_target = FALSE)$Sigma,
    cb(m, .05)
  )) {
    dimnames(S) <- rep(list(paste0("x", 1:15)), 2)
    syntax <- paste0(
      'efa("block1")*F',
      1:3,
      ' =~ ',
      paste(colnames(S), collapse = " + "),
      collapse = "\n"
    )
    fit <- lavaan::cfa(
      syntax,
      sample.cov = S,
      sample.nobs = 1000,
      sample.cov.rescale = FALSE,
      correlation = FALSE,
      rotation = "none",
      std.lv = TRUE
    )
    expect_true(lavaan::lavInspect(fit, "converged"))
    M <- lavaan::lavInspect(fit, "sigma.hat")
    f <- log(det(M)) - log(det(S)) + sum(diag(solve(M, S))) - 15
    expect_equal(evaluate_fit(m, S, "refit")$discrepancy, f, tolerance = 1e-6)
  }
})

test_that("a worse solution is rejected even if the fitter reports success", {
  m <- fixture()
  local_mocked_bindings(refit_efa = function(...) {
    list(uniquenesses = rep(1, 9), loadings = matrix(0, 9, 3), converged = TRUE)
  })
  expect_error(evaluate_fit(m, m$Rpop, "refit"), "worse")
})

test_that("near-singular correlations and boundary uniquenesses are explicit", {
  m <- fixture(9, 1, loading = .9999)
  expect_true(is.finite(evaluate_fit(m, m$Rpop)$rmsea))
  expect_true(evaluate_fit(m, m$Rpop, "refit")$boundary)
  m <- fixture()
  m$loadings[1, ] <- c(1, 0, 0)
  expect_error(evaluate_fit(m, m$Rpop), "Uniquenesses")
})
