test_that("model constructors reproduce population structure and preserve labels", {
  m <- fixture(15)
  rownames(m$loadings) <- paste0("item", 1:15)
  mod <- fa_model(m$loadings, m$Phi)
  expect_s3_class(mod, "fa_model")
  expect_equal(unname(mod$Rpop), m$Rpop)
  expect_identical(rownames(mod$Rpop), rownames(m$loadings))
  expect_equal(mod$df, 63)
  expect_output(print(mod), "15 items, 3 factors")
  expect_identical(as_fa_model(mod), mod)
  expect_identical(as_fa_model(m$loadings)$Phi, diag(3))
  skip_if_not_installed("fungible")
  simulated <- fungible::simFA(Seed = 42)
  expect_identical(as_fa_model(simulated)$Rpop, simulated$Rpop)
  simulated$cn$ModelError$ModelError <- TRUE
  expect_warning(as_fa_model(simulated), "without simulated error")
})

test_that("invalid factor models fail early", {
  L <- fixture()$loadings
  expect_error(fa_model(L, analysis = "cfa"), "efa")
  expect_error(fa_model(1:3), "loadings")
  expect_error(fa_model(L, diag(2)), "loading column")
  expect_error(fa_model(L, matrix(1, 3, 3)), "positive definite")
  expect_error(fa_model(matrix(1, 6, 1)), "positive definite|Uniquenesses")
  expect_error(fa_model(matrix(.3, 4, 2)), "degrees")
  colnames(L) <- letters[1:3]
  P <- diag(3)
  dimnames(P) <- rep(list(rev(colnames(L))), 2)
  expect_error(fa_model(L, P), "order")
})

test_that("method constructors validate their settings", {
  m <- method_tkl(
    eps = .15,
    n_minor = 5,
    max_minor_loading = .3,
    max_minor_count = 1,
    v_bounds = c(.01, .2)
  )
  expect_equal(m$control$NMinorFac, 5)
  expect_equal(m$control$NWmaxLoading, 1)
  expect_equal(m$control$WmaxLoading, .3)
  expect_equal(method_cb()$name, "CB")
  expect_equal(method_wb()$name, "WB")
  expect_error(method_tkl(eps = .5, eps_bounds = c(.1, .4)), "eps")
  expect_error(method_tkl(weights = c(0, 1)), "weights")
  expect_error(method_tkl(n_minor = 0), "NMinorFac")
  expect_error(method_wb(1), "calibration")
  expect_error(method_wb(pilot = 60, max_pilot = 16), "max_pilot")
})
