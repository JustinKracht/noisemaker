test_that("fractional Bartlett draws have the correct covariance and discrepancy", {
  set.seed(83)
  O <- fixture(6, 1)$Rpop
  V <- chol(O)
  m <- 32.5
  draws <- replicate(3000, iw_draw(V, m))
  expect_lt(max(abs(apply(draws, 1:2, mean) - m * O / (m - 7))), .04)
  d <- apply(draws, 3, function(S) ml_discrepancy(chol(S), V))
  expect_lt(
    abs(mean(d) - wb_expected(6, m)),
    4 * stats::sd(d) / sqrt(length(d))
  )
  expect_equal(wb_initial(6, 9, 1e-6, "fixed"), 21 / (9 * 1e-12))
  expect_equal(
    wb_expected(6, wb_initial(6, 9, .05, "fixed")),
    9 * .05^2,
    tolerance = 1e-6
  )
})

test_that("calibrations bind the model, target and scoring convention", {
  m <- fixture(15)
  set.seed(31)
  cal <- calibrate_wb(m, .05)
  expect_true(nrow(cal$history) >= 2)
  expect_equal(cal$history$n[1:2], c(128, 256))
  expect_error(wb(m, .08, cal), "match")
  expect_error(wb(fixture(), .05, cal), "match")
  expect_error(wb(m, .05, cal, fit = "refit"), "match")
  expect_error(wb(m, .05, stats::lm(1:5 ~ 1), fit = "refit"), "fixed")
  expect_error(calibrate_wb(m, 0), "target_rmsea")
  expect_error(calibrate_wb(m, .05, pilot = 17, max_pilot = 16), "max_pilot")
  set.seed(32)
  a <- wb(m, .05, cal)
  set.seed(32)
  b <- wb(m, .05, cal)
  expect_identical(a, b)
  expect_identical(a$m, cal$m)
  expect_identical(attr(a, "diagnostics"), cal)
  expect_equal(wb(m, .05, adjust_target = FALSE)$m, 400)
  draws <- replicate(300, rmsea(wb(m, .05, cal)$Sigma, m$Rpop, 3))
  expect_lt(abs(median(draws) - .05), .002)
  expect_gt(stats::sd(draws), .001)
})

test_that("a capped refit pilot records its uncertainty and unsafe updates fail", {
  set.seed(21)
  m <- fixture()
  cal <- calibrate_wb(m, .05, "refit", 16, 16)
  expect_equal(cal$history$n, 16)
  expect_lt(cal$history$lower, cal$history$upper)
  expect_true(is.finite(wb(m, .05, cal, fit = "refit")$m))
  local_mocked_bindings(iw_draw = function(V, m) crossprod(V))
  expect_error(calibrate_wb(m, .05, pilot = 16), "precision range")
})
