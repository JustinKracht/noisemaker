test_that("batch shape, accessors and fit columns are stable across methods", {
  m <- fixture(15)
  rownames(m$loadings) <- paste0("v", 1:15)
  m <- fa_model(m$loadings, m$Phi)
  set.seed(55)
  for (method in list(method_tkl(), method_cb(), method_wb(pilot = 16, max_pilot = 16))) {
    one <- add_model_error(m, method, .05)
    many <- add_model_error(m, method, .05, n = 3)
    expect_s3_class(one, "noisy_cor")
    expect_s3_class(many, "noisy_cor")
    expect_identical(dim(as.array(one)), c(15L, 15L, 1L))
    expect_identical(dim(as.array(many)), c(15L, 15L, 3L))
    expect_identical(as.matrix(one), one[[1]])
    expect_identical(many[[2]], as.array(many)[, , 2])
    expect_identical(rownames(many[[2]]), rownames(m$loadings))
    expect_identical(many[["model"]], m)
    expect_identical(fit_indices(many)$.draw, 1:3)
    expect_identical(vapply(one$fit, typeof, ""), vapply(many$fit, typeof, ""))
    expect_true(all(many$fit$converged))
    expect_true(all(many$fit$df == 63))
    expect_equal(many$fit$rmsea[2], rmsea(many[[2]], m$Rpop, 3))
    expect_output(print(many), "3 of 3")
    expect_error(as.matrix(many), "multiple")
    expect_error(many[[0]], "integer")
  }
})

test_that("invalid configurations fail before drawing even in keep mode", {
  m <- fixture()
  set.seed(98)
  before <- .Random.seed
  expect_error(add_model_error(m, method_cb()), "Specify")
  expect_error(add_model_error(m, "TKL", .05), "method_tkl")
  expect_error(add_model_error(m, method_cb(), .05, on_error = "k"), "on_error")
  expect_error(add_model_error(m, method_wb(), cfi = .9), "CFI")
  expect_error(add_model_error(m, method_cb(), .05, .95, on_error = "keep"), "CFI")
  expect_error(add_model_error(m, method_tkl(eps = .2), .05, .95), "epsilon")
  expect_error(add_model_error(m, method_tkl(), 0, .95), "perfect-fit")
  expect_error(add_model_error(m, method_tkl(v_bounds = c(.1, .4)), 0), "zero")
  expect_error(add_model_error(m, method_wb(), .05, n = 0), "integer")
  expect_error(add_model_error(m, method_tkl(), .05, fit = "r"), "fit")
  expect_identical(before, .Random.seed)
})

test_that("WB calibrates once and reuses a resolved method across calls", {
  m <- fixture()
  set.seed(7)
  x <- add_model_error(m, method_wb(pilot = 16, max_pilot = 16), .05, n = 4)
  state <- .Random.seed
  set.seed(7)
  cal <- calibrate_wb(m, .05, pilot = 16, max_pilot = 16)
  y <- add_model_error(m, method_wb(cal), .05, n = 4)
  expect_identical(state, .Random.seed)
  expect_identical(x$sigma, y$sigma)
  expect_identical(x$method$calibration, cal)
  expect_true(all(x$fit$m == cal$m))
  expect_error(add_model_error(m, x$method, .06, on_error = "keep"), "match")
  expect_identical(as.matrix(add_model_error(m, method_wb(), 0)), m$Rpop)
})

test_that("TKL supports CFI-only, joint and exact targets", {
  m <- fixture(15)
  set.seed(18)
  x <- add_model_error(m, method_tkl(), cfi = .95)
  expect_true(is.na(x$fit$target_rmsea))
  expect_lt(abs(x$fit$cfi - .95), 1e-6)
  set.seed(18)
  y <- add_model_error(m, method_tkl(), .05)
  set.seed(18)
  z <- add_model_error(m, method_tkl(), .05, y$fit$cfi)
  expect_lt(abs(z$fit$rmsea - .05), 1e-6)
  expect_lt(abs(z$fit$cfi - y$fit$cfi), 1e-6)
  expect_equal(add_model_error(m, method_tkl(), 0, 1)$fit$v, 0)
})

test_that("failed draws keep their place and distinguish bounds from loading retries", {
  m <- fixture()
  set.seed(26)
  ctrl <- method_tkl(v_bounds = c(.001, .002))
  expect_error(add_model_error(m, ctrl, .3), "TKL draw 1 failed.*Missed target rmsea")
  x <- add_model_error(m, ctrl, .3, n = 2, on_error = "keep")
  expect_true(all(is.na(x$sigma)))
  expect_true(all(is.finite(x$fit$rmsea)))
  expect_false(any(x$fit$converged))
  expect_identical(x$fit$.draw, 1:2)
  ctrl <- method_tkl(n_minor = 1, max_minor_loading = .001,
                     max_minor_count = 0, max_tries = 2)
  y <- add_model_error(m, ctrl, .05, on_error = "keep")
  expect_equal(y$fit$attempts, 2)
  expect_match(y$fit$reason, "constraint")
  expect_true(is.na(y$fit$rmsea))
  expect_true(is.na(fit_indices(y, refit = TRUE)$refit_rmsea))
})

test_that("extra refit scores are opt-in, labelled, and isolated from draw errors", {
  m <- fixture(15)
  set.seed(6)
  x <- add_model_error(m, method_tkl(), .05, n = 2)
  expect_null(fit_indices(x)$refit_rmsea)
  expect_equal(fit_indices(x, TRUE)$refit_rmsea[2], evaluate_fit(m, x[[2]], "refit")$rmsea)
  y <- add_model_error(m, method_cb(), .05, fit = "refit")
  local_mocked_bindings(evaluate_fit = function(...) stop("refit error"))
  expect_equal(fit_indices(y, TRUE)$refit_rmsea, y$fit$rmsea)
  expect_match(fit_indices(x, TRUE)$refit_error[1], "refit error")
  expect_error(fit_indices(m), "noisy_cor")
  expect_error(fit_indices(x, 1), "refit")
})

test_that("configuration errors never become missing draws and unrelated warnings surface", {
  m <- fixture()
  expect_error(add_model_error(m, method_tkl(v_bounds = c(1 - 1e-12, 1)),
                               .05, on_error = "keep"), "safe")
  original <- generate_draw
  local_mocked_bindings(generate_draw = function(...) {
    warning("TKL missed unrelated diagnostic")
    original(...)
  })
  expect_warning(add_model_error(m, method_cb(), .05), "unrelated diagnostic")
})

test_that("omitted and explicit fixed scoring consume the same RNG stream", {
  m <- fungible::simFA(Seed = 42)
  for (method in list(method_tkl(), method_cb(), method_wb(pilot = 16, max_pilot = 16))) {
    run <- function(...) {
      set.seed(404)
      x <- add_model_error(m, method, .05, n = 2, ...)
      list(as.array(x), fit_indices(x), .Random.seed)
    }
    expect_identical(run(), run(fit = "fixed"))
  }
})
