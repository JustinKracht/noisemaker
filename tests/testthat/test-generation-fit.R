test_that("omitting fit is identical to fixed for all generators and RNG state", {
  m <- fixture(15)
  for (method in c("TKL", "CB", "WB")) {
    run <- function(...) {
      set.seed(71)
      z <- noisemaker(m, method, ...)
      list(z, .Random.seed)
    }
    expect_identical(run(), run(fit = "fixed"))
  }
})

test_that("refit generation reports the achieved fit on the returned matrix", {
  m <- fixture(15)
  set.seed(83)
  cal <- calibrate_wb(m, .05, "refit", 16, 16)
  for (method in c("TKL", "CB", "WB")) {
    x <- noisemaker(m, method, fit = "refit", wb_mod = if (method == "WB") cal)
    scores <- evaluate_fit(m, x$Sigma, "refit")
    expect_equal(x$rmsea, scores$rmsea)
    expect_equal(x$cfi, scores$cfi)
    expect_identical(attr(x, "diagnostics")$fit, "refit")
    if (method != "WB") expect_lt(abs(x$rmsea - .05), 1e-5)
  }
  expect_identical(attr(x, "diagnostics")$calibration, cal)
  expect_error(noisemaker(m, fit = "anything"), "fit")
})

test_that("joint search can bypass a failed evaluation", {
  f <- function(par) {
    if (par[1] > .9) stop("invalid candidate")
    sum((par - c(.25, .75))^2)
  }
  expect_equal(joint_target(f, c(0, 0), c(1, 1), c(.1, .1), 50), c(.25, .75))
})
