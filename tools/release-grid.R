# Numerical stress checks, separate from the fast unit suite.
# Rscript --vanilla tools/release-grid.R grid.csv
args <- commandArgs(TRUE)
stopifnot(length(args) == 1)
pkgload::load_all(".", helpers = FALSE, debug = FALSE, quiet = TRUE)
source("tests/testthat/helper-model.R")
grid <- expand.grid(
  p = c(9, 15, 30, 60, 120),
  target = c(.03, .05, .08),
  method = c("TKL", "CB"),
  fit = c("fixed", "refit"),
  stringsAsFactors = FALSE
)
grid$seed <- 41000 + seq_len(nrow(grid))
check <- function(row) {
  set.seed(row$seed)
  method <- if (row$method == "CB") method_cb() else method_tkl()
  mod <- fixture(row$p)
  tol <- if (row$fit == "fixed") 1e-6 else 1e-5
  x <- add_model_error(
    mod,
    method,
    row$target,
    fit = row$fit,
    on_error = "keep"
  )
  d <- fit_indices(x)
  error <- NA_real_
  if (d$converged) {
    S <- x$sigma[,, 1]
    stopifnot(isSymmetric(S), all(diag(S) == 1), all(is.finite(chol(S))))
    error <- abs(evaluate_fit(mod, S, row$fit)$rmsea - row$target)
  }
  data.frame(
    row,
    tol,
    error,
    pass = d$converged && error <= tol,
    reason = d$reason
  )
}
results <- do.call(
  rbind,
  lapply(seq_len(nrow(grid)), function(i) check(grid[i, ]))
)
write.csv(results, args[1], row.names = FALSE)
print(subset(results, !pass))
print(table(results$fit, results$method, results$pass))
if (!all(results$pass)) {
  stop("Review exceptions in the numerical stress grid.")
}
