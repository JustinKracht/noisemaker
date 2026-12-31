# Test noisemaker()

library(noisemaker)


mod <- fixture(15)
set.seed(42)

test_that("only TKL accepts a CFI target", {
  for (method in c("CB", "WB")) {
    expect_error(noisemaker(mod, method, target_cfi = .95), "Only TKL")
  }
})

test_that("A warning is given if a `simFA()` model is provided that includes model error", {
  skip_if_not_installed("fungible")
  mod3 <- fungible::simFA(ModelError = list(ModelError = TRUE))
  expect_warning(noisemaker(mod3, method = "WB"))
  expect_warning(noisemaker(mod3, method = "CB"))
  expect_warning(noisemaker(mod3, method = "TKL"))
})
