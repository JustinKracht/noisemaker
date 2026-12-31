test_that("the namespace loads Rcpp before any compiled call", {
  # Other test packages also load Rcpp and can hide a missing import.
  expect_true("Rcpp" %in% names(getNamespaceImports("noisemaker")))
})

test_that("ML discrepancy matches its closed form for scaled identities", {
  for (s in c(.04, .9, 1.2, 9)) {
    expect_equal(
      ml_discrepancy(diag(sqrt(s), 5), diag(5)),
      5 * (s - 1 - log(s))
    )
  }
  # The direct formula loses all digits here. The leading term is h^2 / 2.
  h <- 1e-9
  expect_equal(
    ml_discrepancy(diag(sqrt(1 + h), 5), diag(5)) / (5 * h^2 / 2),
    1,
    tolerance = 1e-6
  )
})

test_that("TKL candidates match the matrix definition and leave inputs unchanged", {
  m <- fixture()
  set.seed(4)
  W <- matrix(stats::rnorm(36), 9)
  original <- W + 0
  u <- seq(.4, .64, length.out = 9)
  for (eps in c(0, .3, 1)) {
    x <- tkl_candidate(.2, eps, m$Rpop, W, u)
    scaled <- W %*% diag((1 - eps)^(0:3))
    scaled <- diag(sqrt(.2 * u / rowSums(scaled^2))) %*% scaled
    S <- m$Rpop + tcrossprod(scaled)
    diag(S) <- 1
    expect_equal(x$W, scaled)
    expect_equal(x$S, S)
    expect_equal(x$U, chol(S))
  }
  expect_identical(W, original)
  # Indefinite and nearly singular matrices fail different checks.
  for (r in c(1.1, 1 - 1e-15)) {
    R <- matrix(c(1, r, r, 1), 2)
    expect_match(tkl_candidate(0, 0, R, matrix(1, 2, 1), c(1, 1)), "singular")
  }
})

test_that("the loading penalty counts loadings and accepts an infinite limit", {
  O <- fixture()$Rpop
  # Every scaled loading is sqrt(.1 * .64), about .253.
  loss <- function(threshold, limit) {
    obj_func(
      c(.1, 0),
      O,
      matrix(1, 9, 1),
      9,
      rep(.64, 9),
      12,
      .05,
      NULL,
      WmaxLoading = threshold,
      NWmaxLoading = limit,
      penalty = 100
    )
  }
  free <- loss(NULL, 0)
  expect_equal(loss(.25, 8), free + 100)
  expect_equal(loss(.25, 9), free)
  expect_equal(loss(.26, 0), free)
  expect_equal(loss(.25, Inf), free)
})

test_that("TKL results keep the item names of the model", {
  L <- fixture()$loadings
  rownames(L) <- letters[1:9]
  m <- fa_model(L)
  set.seed(4)
  expect_identical(dimnames(tkl(m, .05)$RpopME), dimnames(m$Rpop))
})

test_that("fit-space solve keeps the off-diagonals and gives unit variances", {
  B <- solve(fixture()$Rpop)
  diag(B) <- diag(B) * 1.3
  original <- B + 0
  x <- space_matrix(B)
  expect_equal(diag(solve(x)), rep(1, 9))
  expect_equal(x[lower.tri(x)], B[lower.tri(B)])
  expect_identical(B, original)
  expect_error(space_matrix(matrix(c(1, 2, 2, 1), 2)), "not positive definite")
})

test_that("WB draws consume the documented random stream", {
  V <- chol(fixture()$Rpop)
  set.seed(12)
  x <- iw_draw(V, 20.5)
  state <- .Random.seed
  set.seed(12)
  A <- diag(sqrt(stats::rchisq(9, 20.5 + 1 - 1:9)))
  A[lower.tri(A)] <- stats::rnorm(36)
  expect_equal(x, crossprod(forwardsolve(A, V)) * 20.5)
  expect_identical(.Random.seed, state)
})
