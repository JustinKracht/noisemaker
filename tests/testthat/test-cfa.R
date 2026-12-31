test_that("CFA projection respects constrained derivatives and refits", {
  skip_if_not_installed("lavaan")
  S <- diag(6) * .64 + .36
  dimnames(S) <- list(letters[1:6], letters[1:6])
  set.seed(32)
  for (syntax in c(
    "F =~ l*a+l*b+c+d+e+f",
    "F =~ x*a+y*b+c+d+e+f\nx == y^2/.6\na ~~ .64*a",
    "F =~ a+b+c+d+e+f\na ~~ b",
    "F =~ x*a+b+c+d+e+f\nx > .3"
  )) {
    m <- cfa_model(syntax, S)
    x <- add_model_error(m, method_projected_tkl(), .04, n = 3, fit = "refit")
    E <- x[[1]] - S
    G <- solve(S) %*% E %*% solve(S) * (2 - diag(6))
    expect_lt(max(abs(crossprod(m$delta, G[lower.tri(G, TRUE)]))), 1e-7)
    expect_lt(abs(sum(diag(solve(S, E)))), 1e-10)
    expect_equal(diag(x[[1]]), diag(S))
    expect_equal(x$fit$rmsea, rep(.04, 3), tolerance = 1e-6)
    expect_equal(evaluate_fit(m, x[[1]])$df, m$df)
  }
  expect_equal(cfa_model("F =~ l*a+l*b+c+d+e+f", S)$df, 10)
  expect_error(add_model_error(m, method_cb(), .04), "projected")
  expect_error(cfa_model("F =~ .2*a+.2*b+c+d+e+f", S), "reproduce")
  expect_warning(add_model_error(m, method_projected_tkl(), .25), "30%")
})

test_that("CFA reports a missing optional dependency", {
  check_namespace <- base::requireNamespace
  local_mocked_bindings(
    requireNamespace = function(package, ...) {
      if (identical(package, "lavaan")) {
        return(FALSE)
      }
      check_namespace(package, ...)
    },
    .package = "base"
  )
  expect_error(cfa_model("F =~ a + b + c", diag(3)), "Install lavaan")
})

test_that("CFA validates the population and refit input", {
  skip_if_not_installed("lavaan")
  S <- diag(6) * .64 + .36
  syntax <- "F =~ a + b + c + d + e + f"
  expect_error(cfa_model(syntax, S), "matching unique")
  dimnames(S) <- list(letters[1:6], letters[1:6])
  m <- cfa_model(syntax, S)
  expect_error(evaluate_fit(m, diag(5)), "same dimensions")
  expect_error(evaluate_fit(m, S[6:1, 6:1]), "CFA model order")

  extra <- diag(7)
  extra[1:6, 1:6] <- S
  dimnames(extra) <- list(letters[1:7], letters[1:7])
  expect_error(cfa_model(syntax, extra), "variables must match population")
  expect_error(cfa_model("F =~ a + b + c", S[1:3, 1:3]), "positive df")

  L <- c(1, rep(.6, 5))
  boundary <- tcrossprod(L)
  diag(boundary) <- 1
  dimnames(boundary) <- dimnames(S)
  expect_error(
    cfa_model(paste(syntax, "a ~~ 0*a", sep = "\n"), boundary),
    "Positive residual variances"
  )
})

test_that("CFA rejects unsupported derivative layout from the fitter", {
  skip_if_not_installed("lavaan")
  S <- diag(6) * .64 + .36
  dimnames(S) <- list(letters[1:6], letters[1:6])
  inspect <- lavaan::lavInspect
  local_mocked_bindings(
    lavInspect = function(object, what, ...) {
      if (what == "delta") {
        return(list(inspect(object, what, ...)))
      }
      inspect(object, what, ...)
    },
    .package = "lavaan"
  )
  expect_error(cfa_model("F =~ a + b + c + d + e + f", S), "single-group")
})

test_that("CFA rejects an inadmissible numerical fit", {
  skip_if_not_installed("lavaan")
  S <- diag(6) * .64 + .36
  dimnames(S) <- list(letters[1:6], letters[1:6])
  inspect <- lavaan::lavInspect
  local_mocked_bindings(
    lavInspect = function(object, what, ...) {
      if (what == "post.check") {
        return(FALSE)
      }
      inspect(object, what, ...)
    },
    .package = "lavaan"
  )
  expect_error(
    cfa_model("F =~ a + b + c + d + e + f", S),
    "did not converge to an admissible solution"
  )
})

test_that("CFA projection reports an empty orthogonal complement", {
  # Two indicators with one free residual covariance span the remaining
  # direction after the projection enforces their variances.
  mod <- list(
    Rpop = matrix(c(1, .36, .36, 1), 2),
    delta = matrix(c(0, 1, 0), ncol = 1)
  )
  expect_error(cfa_projection(mod), "No residual direction")
})
