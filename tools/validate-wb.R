# Run from the package root. Supply a destination CSV as the first argument.
pkgload::load_all(".", helpers = FALSE, debug = FALSE, quiet = TRUE)
source("tests/testthat/helper-model.R")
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
  mod <- fixture(row$p)
  set.seed(3000 + i)
  cal <- calibrate_wb(mod, row$target, row$fit)
  set.seed(5000 + i)
  scores <- numeric()
  for (n in c(2000, 4000, 8000, 16000)) {
    scores <- c(
      scores,
      replicate(n - length(scores), {
        S <- wb(mod, row$target, cal, fit = row$fit)$Sigma
        evaluate_fit(mod, S, row$fit)$rmsea
      })
    )
    ci <- median_interval(scores)
    pass <- all(abs(ci / row$target - 1) <= .02)
    if (pass || ci[1] > 1.02 * row$target || ci[2] < .98 * row$target) break
  }
  result <- data.frame(
    row,
    m = cal$m,
    pilot = sum(cal$history$n),
    n = length(scores),
    median = median(scores),
    low = ci[1],
    high = ci[2],
    pass = pass
  )
  print(result)
  result
}
out <- do.call(rbind, lapply(seq_len(nrow(cells)), validate))
write.csv(out, commandArgs(TRUE)[1], row.names = FALSE)
