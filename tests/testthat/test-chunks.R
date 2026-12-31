test_that("chunk boundaries preserve draws, diagnostics, calibration and RNG state", {
  mod <- fixture(15)
  for (method in list(
    method_tkl(),
    method_cb(),
    method_wb(pilot = 16, max_pilot = 16)
  )) {
    set.seed(123)
    expected <- add_model_error(mod, method, .05, n = 5)
    state <- .Random.seed
    seen <- integer()
    consume <- function(chunk) {
      rows <- fit_indices(chunk)
      ids <- rows$.draw
      seen <<- c(seen, length(ids))
      expect_equal(chunk$sigma, expected$sigma[,, ids, drop = FALSE])
      ref <- expected$fit[ids, ]
      rownames(ref) <- NULL
      expect_identical(rows, ref)
    }
    set.seed(123)
    resolved <- walk_model_error(
      mod,
      method,
      .05,
      n = 5,
      chunk_size = 2,
      callback = consume
    )
    expect_identical(seen, c(2L, 2L, 1L))
    expect_identical(state, .Random.seed)
    expect_identical(expected$method, resolved)
  }
})

test_that("callbacks and configuration errors stop even under keep", {
  m <- fixture()
  expect_error(walk_model_error(m, method_cb(), .05, callback = 42), "callback")
  expect_error(
    walk_model_error(m, method_cb(), .05, callback = print, chunk_size = 0),
    "chunk_size"
  )
  expect_error(
    walk_model_error(
      m,
      method_cb(),
      .05,
      on_error = "keep",
      callback = function(x) stop("write failed")
    ),
    "write failed"
  )
})

test_that("failures retain absolute indices across chunk boundaries", {
  original <- generate_draw
  calls <- 0L
  local_mocked_bindings(generate_draw = function(...) {
    calls <<- calls + 1L
    if (calls == 3) {
      stop("third simulated failure")
    }
    original(...)
  })
  seen <- list()
  collect <- function(x) seen[[length(seen) + 1L]] <<- x
  walk_model_error(
    fixture(),
    method_cb(),
    .05,
    n = 4,
    chunk_size = 2,
    on_error = "keep",
    callback = collect
  )
  expect_identical(seen[[2]]$fit$.draw, 3:4)
  expect_identical(seen[[2]]$fit$converged, c(FALSE, TRUE))
  expect_true(all(is.na(seen[[2]][[1]])))
  expect_true(all(is.finite(seen[[2]][[2]])))
  calls <- 0L
  expect_error(
    walk_model_error(
      fixture(),
      method_cb(),
      .05,
      n = 4,
      chunk_size = 2,
      callback = collect
    ),
    "CB draw 3 failed"
  )
})
