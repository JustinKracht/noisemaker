test_that("fixed fit agrees with the direct ML expression", {
  O <- fixture()$Rpop
  S <- fixture(loading = .55)$Rpop
  f <- log(det(O)) - log(det(S)) + sum(diag(solve(O, S))) - 9
  expect_equal(rmsea(S, O, 3), sqrt(f / 12))
  expect_equal(cfi(S, O), 1 + f / log(det(S)))
  expect_true(is.na(cfi(diag(4), diag(4))))
  expect_error(rmsea(S, O, 8), "degrees")
  for (bad in list(matrix(1, 9, 9), -O, S * NA_real_, matrix(1, 9, 2))) {
    expect_error(cfi(S, bad))
    expect_error(rmsea(bad, S, 3))
  }
  tiny <- diag(1e-12, 50)
  expect_equal(rmsea(tiny, tiny, 1), 0)
  expect_gt(rmsea(S, S + diag(1e-10, 9), 3), 0)
})

test_that("loss excludes disabled terms and handles perfect targets", {
  O <- fixture()$Rpop
  loss <- function(r, cfi, weights = c(1, 1), v = .1, details = FALSE) {
    obj_func(
      c(v, .2),
      O,
      matrix(1, 9, 1),
      9,
      rep(.64, 9),
      12,
      r,
      cfi,
      weights,
      return_values = details
    )
  }
  expect_true(is.finite(loss(0, 1)))
  expect_equal(loss(0, 1, v = 0), 0, tolerance = 1e-14)
  expect_equal(loss(.05, 1, c(1, 0)), loss(.05, NULL))
  expect_equal(loss(0, .95, c(0, 1)), loss(NULL, .95))
  expect_error(loss(NULL, .95, c(1, 0)), "weights")
  expect_true(is.finite(loss(.05, NULL, v = 1)))
  expect_error(loss(.05, NULL, v = 1, details = TRUE), "singular")
})

test_that("covariance CFI uses the diagonal independence model", {
  O <- fixture()$Rpop
  S <- fixture(loading = .5)$Rpop
  D <- diag(seq_len(9))
  expect_equal(cfi(D %*% S %*% D, D %*% O %*% D), cfi(S, O))
})

test_that("degenerate objective evaluations cannot be returned as solutions", {
  score <- function(W, par = c(0, .2), details = FALSE) {
    obj_func(
      par,
      diag(9),
      W,
      9,
      rep(1, 9),
      12,
      NULL,
      .95,
      return_values = details
    )
  }
  expect_error(score(diag(9), c(-.1, .1)), "par")
  expect_error(score(diag(8)), "Invalid W")
  expect_true(is.finite(score(diag(9))))
  expect_error(score(diag(9), details = TRUE), "undefined")
  expect_true(is.finite(score(matrix(0, 9, 1))))
  expect_error(score(matrix(0, 9, 1), details = TRUE), "zero row")
})
