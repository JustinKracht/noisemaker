test_that("CB reproduces MBESS for the same pattern, discrepancy and normal draw", {
  skip_if_not_installed("MBESS")
  m <- fixture()
  spec <- semify(m)
  set.seed(42)
  ref <- MBESS::Sigma.2.SigmaStar(model = spec$model, model.par = spec$theta,
                                 latent.var = spec$latent_var, discrep = .05^2 * 12)
  set.seed(42)
  expect_lt(max(abs(cb(m, .05) - ref$Sigma.star)), 1e-6)
})

test_that("the projected direction has zero ML score on every free parameter", {
  set.seed(10)
  for (m in list(fixture(6, 1), fixture(15), fixture(15, rho = 0))) {
    for (fit in c("fixed", "refit")) {
      S <- cb(m, .05, fit)
      L <- m$loadings
      P <- solve(m$Rpop)
      G <- P %*% (S - m$Rpop) %*% P
      dL <- G %*% L %*% m$Phi
      expect_lt(max(abs(dL[fit == "refit" | L != 0])), 1e-9)
      expect_lt(max(abs(diag(G))), 1e-9)
      expect_lt(max(abs(crossprod(L, G %*% L))), 1e-9)
      expect_identical(diag(S), rep(1, nrow(S)))
      expect_lt(abs(evaluate_fit(m, S, fit)$rmsea - .05), 1e-7)
    }
  }
})

test_that("CB checks the final refit and scales to large models", {
  set.seed(42)
  m <- fixture(120)
  expect_equal(rmsea(cb(m, .05), m$Rpop, 3), .05)
  local_mocked_bindings(evaluate_fit = function(...) list(rmsea = .04))
  expect_error(cb(fixture(), .05, "refit"), "missed")
})

test_that("CB brackets high targets inside the positive definite interval", {
  mod <- fungible::simFA(Seed = 42)
  set.seed(42)
  S <- cb(mod, target_rmsea = .5)
  expect_true(all(is.finite(chol(S))))
  expect_equal(rmsea(S, mod$Rpop, 3), .5)
  expect_error(cb(fixture(15), 1), "positive-definite interval")
})
