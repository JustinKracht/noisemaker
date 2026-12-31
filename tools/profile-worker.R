# Invoked by profile-workloads.py. Compare like-for-like fixed targets.
args <- commandArgs(TRUE)
src <- args[1]
version <- args[2]
stage <- args[3]
seed <- as.integer(args[4])
dest <- args[5]
method <- args[6]
p <- as.integer(args[7])
n <- as.integer(args[8])
fit <- args[9]
if (version == "current") {
  library(noisemaker, lib.loc = src)
} else {
  for (file in list.files(src, "[.]R$", full.names = TRUE)) {
    source(file)
  }
}
source("tests/testthat/helper-model.R")
mod <- fixture(p)
colnames(mod$loadings) <- paste0("F", 1:3)
mod$h2 <- rep(.36, p)
mod$cn <- list(ModelError = list(ModelError = FALSE))
target <- .05
run <- function(n) {
  if (version != "68126c5") {
    mode <- switch(
      method,
      TKL = method_tkl(),
      CB = method_cb(),
      WB = method_wb()
    )
    batch <- add_model_error(
      mod,
      mode,
      target,
      n = n,
      fit = fit,
      on_error = "keep"
    )
    return(list(sigma = batch$sigma, scores = batch$fit))
  }
  # Share one WB calibration in both implementations. Preserve matrix storage.
  calibration <- if (method == "WB") get_wb_mod(mod)
  sigma <- array(NA_real_, c(p, p, n))
  scores <- data.frame(
    rmsea = rep(NA_real_, n),
    cfi = NA_real_,
    converged = FALSE
  )
  for (i in seq_len(n)) {
    x <- tryCatch(
      noisemaker(mod, method, target, wb_mod = calibration),
      error = identity
    )
    if (!inherits(x, "error")) {
      sigma[,, i] <- x$Sigma
      scores$rmsea[i] <- x$rmsea
      scores$cfi[i] <- x$cfi
      scores$converged[i] <- TRUE
    }
  }
  list(sigma = sigma, scores = scores)
}
# Warm up namespaces and byte compilation using one draw. Re-seed before timing.
set.seed(100)
invisible(run(1))
invisible(gc())
set.seed(seed)
info <- data.frame(version, method, fit, p, k = 3, n, seed, target)
if (stage == "profile") {
  path <- tempfile()
  Rprof(path, interval = .001)
  invisible(run(n))
  Rprof(NULL)
  prof <- summaryRprof(path)
  top <- prof$by.self
  top <- top[seq_len(nrow(top)) <= 20 | top$total.pct >= 50, , drop = FALSE]
  result <- data.frame(
    info[rep(1, nrow(top)), ],
    function_name = rownames(top),
    top,
    sampled_seconds = prof$sampling.time
  )
} else {
  times <- numeric(3)
  warnings <- character()
  for (trial in 1:3) {
    set.seed(seed)
    invisible(gc())
    times[trial] <- system.time(
      x <- withCallingHandlers(run(n), warning = function(w) {
        if (trial == 1) {
          warnings <<- c(warnings, conditionMessage(w))
        }
        invokeRestart("muffleWarning")
      }),
      gcFirst = FALSE
    )["elapsed"]
    if (trial < 3) rm(x)
  }
  scores <- x$scores
  ok <- scores$converged & is.finite(scores$rmsea) & is.finite(scores$cfi)
  q <- function(x) quantile(x[ok], c(.05, .5, .95), names = FALSE)
  r <- q(scores$rmsea)
  cfi_q <- q(scores$cfi)
  tol <- if (fit == "fixed") 1e-6 else 1e-5
  misses <- if (method == "WB") {
    NA
  } else {
    sum(abs(scores$rmsea[ok] - target) > tol)
  }
  result <- data.frame(
    info,
    seconds = median(times),
    fastest = min(times),
    slowest = max(times),
    warnings = length(warnings),
    messages = paste(unique(warnings), collapse = " | "),
    failures = sum(!ok),
    failure_rate = mean(!ok),
    misses,
    rmsea05 = r[1],
    rmsea50 = r[2],
    rmsea95 = r[3],
    cfi05 = cfi_q[1],
    cfi50 = cfi_q[2],
    cfi95 = cfi_q[3],
    R_version = R.version.string,
    BLAS = sessionInfo()$BLAS,
    LAPACK = La_version(),
    platform = R.version$platform
  )
}
write.csv(result, dest, row.names = FALSE)
