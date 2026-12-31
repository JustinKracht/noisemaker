test_that("every generator yields reproducible, admissible singleton and batch results", {
  mod <- as_fa_model(fixture(15))
  methods <- list(
    method_tkl(
      eps = .15,
      v_bounds = c(.01, .6),
      max_minor_loading = .35,
      max_minor_count = 2
    ),
    method_cb(),
    method_wb(pilot = 16, max_pilot = 16)
  )
  for (method in methods) {
    for (fit in c("fixed", "refit")) {
      tol <- if (fit == "fixed") 1e-6 else 1e-5
      run <- function(n) {
        set.seed(710)
        x <- add_model_error(mod, method, rmsea = .05, n = n, fit = fit)
        list(sigma = as.array(x), rows = fit_indices(x), state = .Random.seed)
      }
      batch <- run(3L)
      expect_identical(batch, run(3L))
      one <- run(1L)
      expect_identical(dim(one$sigma), c(15L, 15L, 1L))
      expect_identical(dim(batch$sigma), c(15L, 15L, 3L))
      expect_identical(one$sigma[,, 1], batch$sigma[,, 1])
      expect_true(all(batch$rows$converged))
      for (i in 1:3) {
        S <- batch$sigma[,, i]
        expect_equal(S, t(S), tolerance = 1e-12)
        expect_equal(diag(S), rep(1, 15), tolerance = 1e-12)
        expect_true(all(is.finite(chol(S))))
        score <- evaluate_fit(mod, S, fit)
        expect_lt(abs(score$rmsea - batch$rows$rmsea[i]), 1e-10)
        expect_lt(abs(score$cfi - batch$rows$cfi[i]), 1e-10)
        if (method$name != "WB") expect_lte(abs(score$rmsea - .05), tol)
      }
      if (method$name == "TKL") {
        expect_true(all(batch$rows$v >= .01 & batch$rows$v <= .6))
        expect_true(all(batch$rows$eps == .15))
        set.seed(710)
        for (i in 1:3) {
          x <- tkl(mod, .05, tkl_ctrl = method$control, fit = fit)
          expect_identical(x$RpopME, batch$sigma[,, i])
          expect_lte(max(colSums(abs(x$W) >= .35)), 2)
        }
      }
    }
  }
})

test_that("CFI-only and feasible joint targets meet both absolute tolerances", {
  m <- fixture(15)
  for (fit in c("fixed", "refit")) {
    tol <- if (fit == "fixed") 1e-6 else 1e-5
    set.seed(18)
    a <- add_model_error(m, method_tkl(), cfi = .95, fit = fit)
    expect_lte(abs(a$fit$cfi - .95), tol)
    set.seed(18)
    target <- add_model_error(m, method_tkl(), .05, fit = fit)$fit$cfi
    set.seed(18)
    b <- add_model_error(m, method_tkl(), .05, target, fit = fit)
    expect_lte(abs(b$fit$rmsea - .05), tol)
    expect_lte(abs(b$fit$cfi - target), tol)
  }
})

test_that("one CB projection serves all chunks without changing seeded matrices", {
  m <- as_fa_model(fixture(15))
  prepare <- cb_projection
  calls <- 0L
  local_mocked_bindings(cb_projection = function(...) {
    calls <<- calls + 1L
    prepare(...)
  })
  for (fit in c("fixed", "refit")) {
    set.seed(204)
    reference <- replicate(5, cb(m, .05, fit))
    state <- .Random.seed
    calls <- 0L
    set.seed(204)
    walk_model_error(
      m,
      method_cb(),
      .05,
      fit = fit,
      n = 5,
      chunk_size = 2,
      callback = function(x) {
        expect_identical(
          unname(x$sigma),
          reference[,, x$fit$.draw, drop = FALSE]
        )
        expect_null(x$method$projection)
      }
    )
    expect_identical(calls, 1L)
    expect_identical(.Random.seed, state)
  }
  calls <- 0L
  expect_identical(as.matrix(add_model_error(m, method_cb(), 0)), m$Rpop)
  expect_identical(calls, 0L)
})
