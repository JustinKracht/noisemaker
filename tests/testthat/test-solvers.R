test_that("perfect targets bypass optimization and respect explicit bounds", {
  m <- fixture()
  set.seed(5)
  state <- .Random.seed
  for (fit in list(
    tkl(m, 0),
    tkl(m, NULL, 1),
    tkl(m, 0, 1),
    tkl(m, .05, 1, list(weights = c(0, 1)))
  )) {
    expect_identical(fit$RpopME, m$Rpop)
    expect_true(all(fit$W == 0))
    expect_equal(fit$fn_value, 0, tolerance = 1e-12)
    expect_equal(fit$v, 0)
  }
  expect_identical(.Random.seed, state)
  expect_error(tkl(m, .05, 1), "Inconsistent")
  expect_error(tkl(m, 0, .95), "Inconsistent")
  expect_error(tkl(m, 0, tkl_ctrl = list(v_bounds = c(.1, .2))), "zero")
})

test_that("controls reject malformed bounds, counts and starts", {
  for (opt in list(
    list(v_bounds = 1),
    list(eps_bounds = c(1, .2)),
    list(eps_bounds = c(-1, .2)),
    list(v_bounds = c(0, NA)),
    list(v_bounds = c(.1, .2), v_start = .3),
    list(maxit = 0),
    list(NMinorFac = 0),
    list(max_tries = 1.5),
    list(ncores = 0),
    list(unknown = 1),
    list(1),
    list(debug = 1),
    list(factr = -1),
    list(weights = c(-1, 1)),
    list(weights = c(0, 0)),
    list(weights = c("a", 2)),
    list(eps_start = 2),
    list(optim_type = "ag"),
    list(penalty = -1),
    list(WmaxLoading = -1),
    list(NWmaxLoading = -1)
  )) {
    expect_error(tkl(fixture(), .05, tkl_ctrl = opt))
  }
})

test_that("retry uses a new start, honors maxit and stops at the attempt limit", {
  seen <- list()
  fail <- function(par, fn, method, lower, upper, control) {
    seen[[length(seen) + 1]] <<- list(par, control$maxit)
    stop("forced failure")
  }
  ctrl <- tkl_options(list(optim_type = "optim", max_tries = 2, maxit = 7))
  lo <- c(.001, .1)
  hi <- c(.05, .2)
  set.seed(11)
  expect_warning(
    sol <- tkl_search(
      function(x) -sum(x),
      lo,
      function() hi,
      lo,
      hi,
      ctrl,
      fail
    ),
    "using ga"
  )
  expect_identical(seen, list(list(lo, 7), list(hi, 7)))
  expect_true(all(sol >= lo & sol <= hi))
})

test_that("GA and optim stay within tight bounds and warn on infeasible targets", {
  set.seed(7)
  for (solver in c("ga", "optim")) {
    ctrl <- list(
      optim_type = solver,
      v_bounds = c(.001, .01),
      eps_bounds = c(.1, .2)
    )
    expect_warning(x <- tkl(fixture(), .2, tkl_ctrl = ctrl), "missed")
    expect_true(x$v >= .001 && x$v <= .01 && x$eps >= .1 && x$eps <= .2)
  }
  expect_error(
    tkl(
      fixture(),
      .05,
      tkl_ctrl = list(
        max_tries = 2,
        NMinorFac = 1,
        WmaxLoading = .001,
        NWmaxLoading = 0
      )
    ),
    "constraint"
  )
})

test_that("low-rank minor factors work at large p and results reproduce", {
  m <- fixture(60)
  run <- function() {
    set.seed(42)
    tkl(m, .05, tkl_ctrl = list(NMinorFac = 1))
  }
  x <- run()
  expect_identical(x, run())
  expect_equal(x$rmsea, .05, tolerance = 1e-4)
  expect_true(all(is.finite(chol(x$RpopME))))
  expect_equal(x$rmsea, rmsea(x$RpopME, m$Rpop, 3))
  expect_equal(x$cfi, cfi(x$RpopME, m$Rpop))
})

test_that("unsafe starts and invalid solver output cannot escape the bounds", {
  m <- fixture()
  expect_error(tkl(m, .05, tkl_ctrl = list(v_bounds = c(1 - 1e-12, 1))), "safe")
  expect_error(tkl(m, .05, tkl_ctrl = list(v_start = 1)), "safe")
  local_mocked_bindings(tkl_search = function(loss, initial, ...) {
    expect_equal(initial, c(.2, .1))
    c(-.2, 0)
  })
  expect_error(
    tkl(
      m,
      .05,
      tkl_ctrl = list(optim_type = "optim", v_start = .2, eps_start = .1)
    ),
    "outside bounds"
  )
})

test_that("debug mode forwards optimizer tracing controls", {
  opt <- function(par, fn, method, lower, upper, control) {
    expect_equal(control$trace, 5)
    expect_equal(control$REPORT, 1)
    list(par = par, convergence = 0)
  }
  expect_equal(
    tkl_search(
      sum,
      .2,
      NULL,
      0,
      1,
      tkl_options(list(optim_type = "optim", debug = TRUE)),
      opt
    ),
    .2
  )
})
