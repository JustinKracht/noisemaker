test_that("single-target searches fix epsilon and honor the scoring convention", {
  m <- fixture(15)
  for (fit in c("fixed", "refit")) {
    set.seed(42)
    x <- tkl(m, .05, fit = fit)
    expect_equal(x$eps, .2)
    expect_lt(abs(evaluate_fit(m, x$RpopME, fit)$rmsea - .05), 1e-5)
    set.seed(42)
    y <- tkl(m, NULL, .95, list(eps = .15), fit)
    expect_equal(y$eps, .15)
    expect_lt(abs(evaluate_fit(m, y$RpopME, fit)$cfi - .95), 1e-5)
  }
  expect_error(tkl(m, .05, .95, list(eps = .1)), "one active")
  expect_error(tkl(m, .05, tkl_ctrl = list(eps = 1.1)), "eps")
  expect_error(
    tkl(m, .05, tkl_ctrl = list(optim_type = "ga"), fit = "refit"),
    "auto"
  )
  expect_error(tkl(m, .05, fit = "r"), "fit")
  expect_error(
    solve_tkl(
      function(...) stop("no fit"),
      c(0, 0),
      c(1, 1),
      NULL,
      tkl_options(list()),
      c(1, 0),
      .05,
      NULL,
      "refit"
    ),
    "No valid"
  )
  expect_equal(single_target(function(x) x + 1, 0, 1, FALSE, 10), 0)
  expect_equal(
    single_target(function(x) (x - .15) * (x - .8), 0, 1, TRUE, 50),
    .15
  )
})

test_that("known feasible joint targets are recovered for a fixed draw", {
  m <- fixture(15)
  set.seed(18)
  x <- tkl(m, .05)
  set.seed(18)
  y <- tkl(m, .05, x$cfi, list(v_start = x$v, eps_start = x$eps))
  expect_true(all(attr(y, "diagnostics")$target_met))
  expect_equal(y$RpopME, x$RpopME)
  set.seed(18)
  expect_warning(z <- tkl(m, .2, .99, list(v_bounds = c(.001, .01))), "missed")
  expect_false(all(attr(z, "diagnostics")$target_met))
})

test_that("loading retries are bounded and counted", {
  m <- fixture()
  set.seed(38)
  x <- tkl(m, .05)
  y <- tkl(m, .05)
  bound <- mean(c(max(abs(x$W)), max(abs(y$W))))
  expect_gt(max(abs(x$W)), bound)
  set.seed(38)
  z <- tkl(
    m,
    .05,
    tkl_ctrl = list(WmaxLoading = bound, NWmaxLoading = 0, max_tries = 2)
  )
  expect_equal(attr(z, "diagnostics")$rejected, 1)
  expect_equal(z$W, y$W)
})

test_that("explicit epsilon persists for perfect targets and joint search needs no oracle", {
  m <- fixture(15)
  expect_equal(tkl(m, 0, tkl_ctrl = list(eps = .3))$eps, .3)
  set.seed(18)
  target <- tkl(m, .05, tkl_ctrl = list(eps = .15))$cfi
  set.seed(18)
  x <- tkl(m, .05, target)
  expect_lt(abs(x$cfi - target), 1e-6)
  expect_lt(abs(x$rmsea - .05), 1e-6)
})
