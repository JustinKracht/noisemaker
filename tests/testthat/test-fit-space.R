test_that("fixed limits agree with independent equicorrelation calculations", {
  m <- fa_model(matrix(.6, 8))
  x <- fit_space(m)
  expect_equal(x$curve$cfi_min[1], 1)
  expect_equal(x$curve$cfi_max[1], 1)
  # Symmetry and uniqueness imply constant correlations at both extrema.
  score <- function(r) evaluate_fit(m, diag(8) * (1 - r) + r)
  for (interval in list(c(0, .36), c(.36, .99))) {
    root <- stats::uniroot(function(r) score(r)$rmsea - .08, interval,
                           tol = 1e-13)$root
    bound <- if (root < .36) x$curve$cfi_min else x$curve$cfi_max
    expect_equal(score(root)$cfi, bound[x$curve$rmsea == .08], tolerance = 1e-8)
  }
  r0 <- evaluate_fit(m, diag(8))$rmsea
  expect_equal(fit_space(m, r0)$curve$cfi_min, -Inf)
  expect_equal(check_fit_pair(m, c(.05, .06, .08), .95)$fixed_possible,
               c(FALSE, TRUE, TRUE))
  expect_equal(check_fit_pair(m, .08, c(.95, .90))$stricter, c("CFI", "RMSEA"))
  inverse <- check_fit_pair(m, x$cutoffs$projected_rmsea, x$cutoffs$cfi)
  expect_true(all(inverse$projected_match & inverse$fixed_possible))
})

test_that("projected and general population draws agree with the map", {
  set.seed(81)
  m <- as_fa_model(fixture(15))
  x <- add_model_error(m, method_projected_tkl(), .05)
  expect_equal(x$fit$cfi, fit_space(m, .05)$curve$projected_cfi)
  for (i in 1:5) {
    S <- stats::cov2cor(stats::rWishart(1, 200, m$Rpop)[, , 1])
    score <- evaluate_fit(m, S)
    expect_true(check_fit_pair(m, score$rmsea, score$cfi)$fixed_possible)
  }
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  space <- fit_space(m)
  p <- plot(space, x) + ggplot2::labs(title = "Population fit")
  expect_true(inherits(p, "ggplot"))
  expect_equal(p$labels$title, "Population fit")
  expect_equal(ggplot2::layer_data(p, 5)$y, x$fit$cfi)
  expect_silent(print(p))
  plain <- ggplot2::autoplot(space, ylim = c(0, 1))
  expect_true(inherits(plain, "ggplot"))
  expect_equal(length(plain$layers), 4L)
  expect_silent(print(plain))
  expect_error(plot(fit_space(matrix(.6, 8)), x), "same population")
  expect_error(fit_space(matrix(0, 8)), "independence")
  expect_error(check_fit_pair(m, 1:2, 1:3), "equal numbers")
  expect_error(fit_space(m, -.05), "rmsea")
  expect_error(fit_space(m, cfi = 1.1), "cfi")
})

test_that("CFA curves use constrained degrees of freedom", {
  skip_if_not_installed("lavaan")
  S <- diag(6) * .64 + .36
  dimnames(S) <- list(letters[1:6], letters[1:6])
  m <- cfa_model("F =~ l*a+l*b+c+d+e+f", S)
  expect_equal(fit_space(m)$kappa, -log(det(S)) / 10)
})

test_that("fit space validates available directions and prints the cutoffs", {
  m <- fa_model(matrix(.6, 8))
  x <- fit_space(m, .05)
  expect_output(result <- print(x), "Fixed population ML")
  expect_output(print(x), "Maximum RMSEA meeting each CFI cutoff")
  expect_identical(result, x)

  expect_error(space_limits(fa_model(matrix(0, 8)), .05), "non-independence")
  skip_if_not_installed("lavaan")
  S <- diag(2) * .64 + .36
  dimnames(S) <- list(c("a", "b"), c("a", "b"))
  small <- cfa_model("F =~ .6*a + .6*b", S)
  expect_error(fit_space(small, .05), "At least three indicators")
})

test_that("Newton iteration reports an unresolved diagonal", {
  # Near zero, each damped scalar Newton step grows the precision by
  # roughly a factor of 1.5. This start needs more than 100 iterations.
  expect_error(space_matrix(matrix(1e-80, 1, 1)), "Could not resolve")
})

test_that("unresolved fit-space endpoints are missing and cannot be plotted", {
  m <- fa_model(matrix(.6, 8))
  x <- fit_space(m, .05)
  local_mocked_bindings(space_matrix = function(...) stop("Numerical failure"))
  messages <- character()
  limits <- withCallingHandlers(fit_space(m, .05), warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_match(messages[1], "Numerically unresolved CFI minimum")
  expect_match(messages[2], "Numerically unresolved CFI maximum")
  expect_true(all(is.na(limits$curve[c("cfi_min", "cfi_max")])))
  expect_error(suppressWarnings(plot(x)), "Choose a smaller RMSEA range")
})
