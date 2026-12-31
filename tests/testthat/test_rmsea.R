# Test rmsea()

library(noisemaker)

X <- fixture(5, 1)$Rpop

test_that("RMSEA value agrees with the RMSEA value from `simFA()`", {
  skip_if_not_installed("fungible")
  mod <- fungible::simFA(ModelError = list(ModelError = TRUE), Seed = 42)
  expect_equal(
    rmsea(mod$RpopME, mod$Rpop, k = 3),
    mod$ModelErrorFitStats$RMSEA_theta
  )
})

test_that("The function throws an error if k is not a non-negative integer", {
  expect_error(rmsea(X, X, k = 1.2))
  expect_error(rmsea(X, X, k = "a"))
  expect_error(rmsea(X, X, k = -0.1))
})
