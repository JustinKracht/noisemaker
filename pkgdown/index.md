# noisemaker

Generate population correlation matrices with controlled model error for factor
analysis simulations. Specify a model and a fit target, then generate one matrix
or a batch.

## Get started

Install the development version from GitHub.

```r
install.packages("remotes")
remotes::install_github("JustinKracht/noisemaker")
```

Generate ten correlation matrices at a population RMSEA of 0.05.

```r
library(noisemaker)

set.seed(42)
Lambda <- kronecker(diag(3), matrix(0.6, 5, 1))
Phi <- matrix(0.3, 3, 3)
diag(Phi) <- 1
model <- fa_model(Lambda, Phi)
draws <- add_model_error(model, method_tkl(eps = 0.2), rmsea = 0.05, n = 10)
fit_indices(draws)
```

## Explore the documentation

| Page | What you’ll find |
|---|---|
| [Function reference](reference/index.html) | Arguments, return values, and examples for model specification, generation, and scoring. |
| [Vignette](articles/simulate-model-error.html) | A worked introduction to simulating population correlation matrices with model error. |
| [Methods guide](methods.html) | Choosing a method and fit targets, with a projected CFI calculator. |
| [Simulation studies](studies.html) | Rendered reports on refitting, feasible fit pairs, and dynamic cutoffs, with the source and archived results. |
