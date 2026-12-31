test_that("cutoffs report failures, power and suppression", {
  set.seed(21)
  m <- matrix(.6, 8)
  a <- dynamic_cutoffs(
    m,
    300,
    .05,
    reps = 5000,
    engine = "approx",
    min_power = 1
  )
  expect_true(all(is.na(a$cutoff)))
  expect_true(all(is.na(a$eps)))
  expect_equal(
    a$quantile[1],
    sqrt((stats::qchisq(.95, 20) - 20) / 6000),
    tolerance = .05
  )
  b <- dynamic_cutoffs(m, 300, .05, reps = 10, min_power = 0)
  expect_equal(nrow(b), 6)
  expect_true(all(b$alt_ok + b$alt_failed == 10))
  expect_equal(b$cutoff, b$quantile)
  expect_error(dynamic_cutoffs(m, 5, .05), "n")
  skip_if_not_installed("lavaan")
  S <- diag(6) * .64 + .36
  dimnames(S) <- list(letters[1:6], letters[1:6])
  cfa <- cfa_model("F =~ l*a+l*b+c+d+e+f", S)
  sim <- dynamic_cutoffs(cfa, 500, .05, eps = .2, reps = 4)
  expect_true(all(sim$alt_ok == 4 & sim$null_ok == 4))
})

test_that("dynamic cutoffs validate concentration and approximation degrees of freedom", {
  expect_error(
    dynamic_cutoffs(matrix(.6, 8), 300, .05, eps = numeric(0)),
    "numeric eps"
  )
  skip_if_not_installed("lavaan")
  S <- diag(6) * .64 + .36
  dimnames(S) <- list(letters[1:6], letters[1:6])
  m <- cfa_model("F =~ .6*a + .6*b + .6*c + .6*d + .6*e + .6*f", S)
  expect_equal(m$df, choose(6, 2))
  expect_error(
    dynamic_cutoffs(m, 300, .05, engine = "approx"),
    "baseline df greater"
  )
})

test_that("dynamic cutoffs stop if every null refit fails", {
  local_mocked_bindings(refit_efa = function(...) stop("Null fitting failure"))
  expect_error(
    dynamic_cutoffs(matrix(.6, 8), 300, .05, eps = .2, reps = 3),
    "All correct-model fits failed"
  )
})

test_that("dynamic cutoffs retain counts when all alternative draws fail", {
  local_mocked_bindings(generate_draw = function(...) {
    stop("Alternative rejected")
  })
  set.seed(21)
  x <- dynamic_cutoffs(matrix(.6, 8), 300, .05, eps = .2, reps = 4)
  expect_equal(x$null_ok, rep(4L, 2))
  expect_equal(x$alt_ok, rep(0L, 2))
  expect_equal(x$alt_failed, rep(4L, 2))
  expect_true(all(is.na(x$power) & is.na(x$cutoff)))
})
