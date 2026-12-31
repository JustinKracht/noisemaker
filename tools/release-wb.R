# From the repository root: Rscript --vanilla tools/release-wb.R results.csv
# This long study is separate from testthat. Use fresh pilots and validation
# streams, and account for the four preplanned looks within each cell.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
pkgload::load_all(".", helpers = FALSE, debug = FALSE, quiet = TRUE)
source("tests/testthat/helper-model.R")
looks <- c(2000L, 4000L, 8000L, 16000L)
cells <- rbind(
  expand.grid(
    p = c(9, 15, 30),
    target = c(.03, .05, .08),
    fit = "fixed",
    stringsAsFactors = FALSE
  ),
  data.frame(p = c(9, 15), target = .05, fit = "refit")
)
validate <- function(i) {
  row <- cells[i, ]
  model <- as_fa_model(fixture(row$p))
  pilot_seed <- 73000L + i
  draw_seed <- 84000L + i
  set.seed(pilot_seed)
  cal <- calibrate_wb(model, row$target, row$fit)
  set.seed(draw_seed)
  scores <- numeric()
  failures <- 0L
  consume <- function(chunk) {
    d <- fit_indices(chunk)
    failures <<- failures + sum(!d$converged)
    scores <<- c(scores, d$rmsea)
  }
  status <- "inconclusive"
  ci <- c(NA_real_, NA_real_)
  for (n in looks) {
    walk_model_error(
      model,
      method_wb(cal),
      rmsea = row$target,
      fit = row$fit,
      n = n - length(scores),
      on_error = "keep",
      callback = consume,
      chunk_size = 250
    )
    if (failures || any(!is.finite(scores))) {
      status <- "draw_error"
      ci[] <- NA_real_
      break
    }
    # Order-statistic confidence interval for a continuous median.
    j <- qbinom(.025 / length(looks), n, .5)
    ci <- sort(scores)[c(j, n + 1 - j)]
    if (all(abs(ci / row$target - 1) <= .02)) {
      status <- "pass"
    }
    if (ci[1] > 1.02 * row$target || ci[2] < .98 * row$target) {
      status <- "outside"
    }
    if (status != "inconclusive") break
  }
  data.frame(
    row,
    pilot_seed,
    draw_seed,
    pilot_n = sum(cal$history$n),
    m = cal$m,
    n = length(scores),
    failures,
    median = median(scores),
    low = ci[1],
    high = ci[2],
    status
  )
}
results <- NULL
for (i in seq_len(nrow(cells))) {
  result <- validate(i)
  print(result)
  results <- rbind(results, result)
  write.csv(results, args[1], row.names = FALSE)
}
if (any(results$status != "pass")) {
  stop("WB release criteria unresolved. See results CSV.")
}
