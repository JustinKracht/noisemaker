# Run from the package root. Optional first argument selects a CSV destination.
pkgload::load_all(".", helpers = FALSE, debug = FALSE, quiet = TRUE)
source("tests/testthat/helper-model.R")
m <- fixture(15)
grid <- expand.grid(
  seed = 1:100,
  solver = c("optim", "auto"),
  constrained = c(FALSE, TRUE),
  stringsAsFactors = FALSE
)
run <- function(row) {
  set.seed(row$seed)
  ctrl <- list(optim_type = row$solver)
  if (row$constrained) {
    ctrl <- c(ctrl, list(WmaxLoading = .2, NWmaxLoading = 1))
  }
  x <- tryCatch(tkl(m, .05, tkl_ctrl = ctrl), error = function(e) e)
  if (inherits(x, "error")) {
    return(data.frame(
      row,
      error = conditionMessage(x),
      rejected = NA,
      v = NA,
      eps = NA,
      largest = NA,
      rmsea = NA
    ))
  }
  data.frame(
    row,
    error = "",
    rejected = attr(x, "diagnostics")$rejected,
    v = x$v,
    eps = x$eps,
    largest = max(abs(x$W)),
    rmsea = x$rmsea
  )
}
results <- do.call(
  rbind,
  lapply(seq_len(nrow(grid)), function(i) run(grid[i, ]))
)
print(table(
  results$solver,
  results$constrained,
  failed = nzchar(results$error)
))
print(aggregate(
  cbind(v, eps, largest, rmsea) ~ solver + constrained,
  results,
  median
))
print(aggregate(rejected ~ solver + constrained, results, sum))
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
  write.csv(results, args[1], row.names = FALSE)
}
