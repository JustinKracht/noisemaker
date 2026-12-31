test_that("the default dispatches to TKL without simFA metadata", {
  m <- fixture()
  set.seed(12)
  a <- noisemaker(m)
  set.seed(12)
  expect_identical(a, noisemaker(m, "TKL"))
  expect_named(a, c("Sigma", "rmsea", "cfi", "fn_value", "m", "v", "eps", "W"))
  for (method in list("T", NA, c("TKL", "CB"), NULL, 1)) {
    expect_error(noisemaker(m, method), "method")
  }
})

test_that("inconsistent models fail before simulation", {
  m <- fixture()
  expect_error(wb(within(m, h2 <- rep(.5, 9)), 0), "h2")
  expect_error(cb(within(m, Rpop <- diag(9)), 0), "Rpop")
  expect_error(semify(within(m, Phi <- diag(2))), "dimensions")
  expect_error(wb(within(m, loadings[1, 1] <- Inf), 0), "loadings")
  expect_error(wb(fixture(loading = 1.1), 0))
  expect_error(cb(fixture(4, 2), .05), "degrees")
  for (x in list(NA_real_, Inf, NaN, numeric(), c(.1, .2), matrix(.1))) {
    expect_error(noisemaker(m, target_rmsea = x), "target_rmsea")
    expect_error(noisemaker(m, target_cfi = x), "target_cfi")
  }
})

test_that("CB and WB accept exact fit without calibration or draws", {
  m <- fixture()
  set.seed(19)
  state <- .Random.seed
  expect_identical(wb(m, 0), list(Sigma = m$Rpop, m = Inf))
  expect_identical(cb(m, 0), m$Rpop)
  expect_identical(.Random.seed, state)
  expect_equal(semify(m)$latent_var, paste0("F", 1:3))
  expect_equal(length(semify(fixture(6, 1))$theta), 12)
  expect_error(wb(m, .05, adjust_target = NA), "adjust_target")
  expect_error(get_wb_mod(m, n = 1.2), "integer")
  expect_error(get_wb_mod(m, values = 2), "integer")
  expect_error(get_wb_mod(m, lower = .09, upper = .08), "lower")
})

test_that("every generator rejects invalid targets and models", {
  m <- fixture()
  for (f in list(tkl, cb, wb, noisemaker)) {
    for (x in list("a", -.01, 1.01)) {
      expect_error(f(m, target_rmsea = x), "target_rmsea")
    }
    expect_error(f(m, target_rmsea = NULL), "target_rmsea")
    for (x in list("a", NULL, list(a = 1))) {
      expect_error(f(x, target_rmsea = .05), "must contain loadings")
    }
  }
  for (x in list("a", 1.01)) {
    expect_error(tkl(m, target_cfi = x), "target_cfi")
    expect_error(noisemaker(m, target_cfi = x), "target_cfi")
  }
})
