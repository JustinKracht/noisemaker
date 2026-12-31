# Run from the repository root with Rscript --vanilla tools/compare-fit.R path.csv
# Uses the source tree so an installed copy cannot mask the implementation.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
pkgload::load_all(".", helpers = FALSE, debug = FALSE, quiet = TRUE)

# Change one parameter at a time around the .60/.30 reference model.
profiles <- data.frame(
  loading = c(.6, .45, .75, .6, .6),
  rho = c(.3, .3, .3, 0, .3),
  minor = c(50, 50, 50, 50, 5)
)
grid <- expand.grid(
  p = c(15, 60, 9, 30, 120),
  target = c(.03, .05, .08),
  method = c("TKL", "WB", "CB"),
  profile = 1:5,
  draw = 1:3,
  stringsAsFactors = FALSE
)
grid <- subset(
  grid,
  (profile == 1 | p == 15) & (profile != 5 | method == "TKL")
)
# MBESS constructs a dense p^2 by p(p+1)/2 matrix. Bound the legacy benchmark.
grid <- subset(grid, method != "CB" | p <= 30 | (p == 60 & draw == 1))
grid <- cbind(grid, profiles[grid$profile, ])
grid$seed <- 42000 + seq_len(nrow(grid))

model <- function(p, loading, rho) {
  L <- diag(3)[rep(1:3, each = p / 3), ] * loading
  P <- matrix(rho, 3, 3)
  diag(P) <- 1
  O <- tcrossprod(L %*% P, L)
  diag(O) <- 1
  list(loadings = L, Phi = P, Rpop = O)
}

measure <- function(row) {
  set.seed(row$seed)
  m <- model(row$p, row$loading, row$rho)
  result <- list(
    fixed = NA_real_,
    refit = NA_real_,
    cfi_fixed = NA_real_,
    cfi_refit = NA_real_,
    boundary = NA,
    converged = NA,
    generate_ms = NA_real_,
    fixed_ms = NA_real_,
    refit_ms = NA_real_,
    matrix_bytes = NA_real_,
    error = ""
  )
  notes <- character()
  clock <- function() unname(proc.time()["elapsed"]) * 1000
  tryCatch(
    withCallingHandlers(
      {
        begin <- clock()
        # WB uses raw m = 1 / target^2. This deliberately isolates scoring
        # from the regression calibration, which targets fixed fit.
        S <- switch(
          row$method,
          TKL = tkl(
            m,
            row$target,
            tkl_ctrl = list(NMinorFac = row$minor)
          )$RpopME,
          CB = cb(m, row$target),
          WB = wb(m, row$target, adjust_target = FALSE)$Sigma
        )
        result$generate_ms <- clock() - begin
        result$matrix_bytes <- as.numeric(object.size(S))
        begin <- clock()
        a <- evaluate_fit(m, S)
        result$fixed_ms <- clock() - begin
        result$fixed <- a$rmsea
        result$cfi_fixed <- a$cfi
        begin <- clock()
        b <- evaluate_fit(m, S, "refit")
        result$refit_ms <- clock() - begin
        result$refit <- b$rmsea
        result$cfi_refit <- b$cfi
        result$boundary <- b$boundary
        result$converged <- b$converged
      },
      warning = function(w) {
        notes <<- c(notes, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) result$error <<- conditionMessage(e)
  )
  data.frame(
    row,
    as.data.frame(result),
    warning = paste(notes, collapse = " | ")
  )
}

invisible(gc(reset = TRUE))
rows <- lapply(seq_len(nrow(grid)), function(i) measure(grid[i, ]))
print(gc()) # R heap high-water marks since the grid began
results <- do.call(rbind, rows)
write.csv(results, args[1], row.names = FALSE)
print(table(results$method, failed = nzchar(results$error)))
print(aggregate(
  cbind(fixed, refit, difference = fixed - refit) ~ method + target,
  results,
  median
))
print(sessionInfo())
