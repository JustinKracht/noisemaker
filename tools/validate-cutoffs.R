# Run from the package root with lavaan installed.
for (src in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(src)
S <- diag(6) * .64 + .36
dimnames(S) <- list(letters[1:6], letters[1:6])
mod <- cfa_model("F =~ l*a + l*b + c + d + e + f", S)
set.seed(42)
for (n in c(200, 500, 1000)) {
  print(rbind(dynamic_cutoffs(mod, n, .05, reps = 100),
              dynamic_cutoffs(mod, n, .05, engine = "approx", reps = 50000)))
}
