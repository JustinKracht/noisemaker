# Test tkl()

library(noisemaker)

# RMSEA .05 and CFI .95 cannot both be met with these loadings.
mod <- fixture(15, loading = .7)
set.seed(42)

test_that("legacy solvers reach single targets and compromise on joint targets", {
  for (solver in c("ga", "optim")) {
    ctrl <- list(optim_type = solver)
    a <- tkl(mod, target_rmsea = .05, tkl_ctrl = ctrl)
    expect_equal(a$Rpop, mod$Rpop)
    expect_equal(dim(a$RpopME), dim(mod$Rpop))
    expect_lt(abs(a$rmsea - .05), .001)
    b <- tkl(mod, target_cfi = .95, tkl_ctrl = ctrl)
    expect_lt(abs(b$cfi - .95), .001)
    expect_warning(x <- tkl(mod, .05, .95, ctrl), "missed an active target")
    expect_lt(abs(x$rmsea - .05), .05)
    expect_lt(abs(x$cfi - .95), .05)
  }
})

test_that("The bounds on v and eps are working as intended.", {
  expect_warning(
    sol <- tkl(
      mod = mod,
      target_cfi = 0.95,
      target_rmsea = 0.05,
      tkl_ctrl = list(v_bounds = c(0, .2), eps_bounds = c(0, .05))
    ),
    "missed an active target"
  )
  expect_true(sol$v <= .2)
  expect_true(sol$eps <= .05)
})

test_that("Function works when CFI and RMSEA are specified and `ga()` is used with NWmaxLoading constraints.", {
  expect_warning(
    sol <- tkl(
      mod = mod,
      target_cfi = 0.95,
      target_rmsea = 0.05,
      tkl_ctrl = list(optim_type = "ga", WmaxLoading = .3, NWmaxLoading = 3)
    ),
    "missed an active target"
  )
  expect_equal(sol$Rpop, mod$Rpop)
  expect_equal(dim(sol$RpopME), dim(mod$Rpop))
  expect_true(abs(sol$cfi - 0.95) < 0.05)
  expect_true(abs(sol$rmsea - 0.05) < 0.05)
  expect_false(any(apply(sol$W, 2, function(x) sum(abs(x) >= .3)) > 3))
})
