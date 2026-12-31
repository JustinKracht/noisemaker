# Run from the package root. Pair the initial normal draws across eps values.
pkgload::load_all(".", helpers = FALSE, debug = FALSE, quiet = TRUE)
model <- fa_model(kronecker(diag(3), matrix(.6, 5)), .7 * diag(3) + .3)

compare_shape <- function(eps) {
  set.seed(42)
  draws <- add_model_error(
    model,
    method_projected_tkl(eps),
    rmsea = .05,
    n = 100,
    fit = "refit",
    on_error = "keep"
  )
  scores <- fit_indices(draws)
  ok <- which(scores$converged)
  # Fraction of squared Frobenius norm in the largest positive eigenmode.
  share <- vapply(
    ok,
    function(i) {
      d <- eigen(
        draws[[i]] - model$Rpop,
        symmetric = TRUE,
        only.values = TRUE
      )$values
      max(d)^2 / sum(d^2)
    },
    numeric(1)
  )
  data.frame(
    eps,
    successes = length(ok),
    median_share = median(share),
    max_rmsea_error = max(abs(scores$rmsea[ok] - .05))
  )
}
print(do.call(rbind, lapply(c(0, .2, .5, 1), compare_shape)))
