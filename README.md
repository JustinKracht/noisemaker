
<!-- README.md is generated from README.Rmd. Please edit that file -->

# noisemaker <img src="man/figures/logo.png" align="right" width="120" alt="noisemaker hex sticker"/>

<!-- badges: start -->

[![Test coverage](https://github.com/JustinKracht/noisemaker/actions/workflows/test-coverage.yaml/badge.svg?branch=main)](https://github.com/JustinKracht/noisemaker/actions/workflows/test-coverage.yaml)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

Generate population correlation matrices with controlled model error for
factor analysis simulations. Choose a method, specify a target and
generate one matrix or a batch.

The [package website](https://justinkracht.github.io/noisemaker/) includes
the function reference, vignette, simulation studies, and an interactive
[methods guide](https://justinkracht.github.io/noisemaker/methods.html).

## Installation

You can install the development version from
[GitHub](https://github.com/) with:

``` r
# install.packages("devtools")
devtools::install_github("JustinKracht/noisemaker")
```

To also build the vignette when the package is installed (highly
recommended), you can use:

``` r
devtools::install_github("JustinKracht/noisemaker", build_vignettes = TRUE)
```

## Generate a batch

``` r
library(noisemaker)
set.seed(42)
Lambda <- kronecker(diag(3), matrix(.6, 5, 1))
Phi <- matrix(.3, 3, 3)
diag(Phi) <- 1
mod <- fa_model(Lambda, Phi)
x <- add_model_error(mod, method_tkl(eps = .2), rmsea = .05, n = 100)
x
#> <noisy_cor> TKL (fixed) | 15 x 15 | 100 of 100 draws succeeded
dim(as.array(x))
#> [1]  15  15 100
head(fit_indices(x)[, c(".draw", "rmsea", "cfi", "v", "eps")], 3)
#>   .draw rmsea       cfi         v eps
#> 1     1  0.05 0.9475573 0.1163655 0.2
#> 2     2  0.05 0.9487077 0.1120742 0.2
#> 3     3  0.05 0.9469992 0.1230747 0.2
```

Use `x[[1]]` to extract the first matrix. For a one-draw result,
`as.matrix(x)` also works. If you already have a `fungible::simFA()`
model, pass it directly or use `as_fa_model()`.

| Method | Target | Interpretation |
|----|----|----|
| `method_tkl()` | RMSEA, CFI or both | Minor common factors introduce error. For one target the default epsilon is .2. |
| `method_projected_tkl()` | RMSEA | Vary minor-factor concentration with `eps` while keeping the generating model stationary. Use `fit = "refit"` to check ML CFA or EFA fit. |
| `method_cb()` | RMSEA | Each matrix targets the requested discrepancy along a projected direction. |
| `method_wb()` | Median RMSEA | Individual draws vary. The batch shares one calibration. |

### Choose what to score

By default the target applies to the original model matrix. To check how
much error an exploratory factor analysis can absorb, request an
additional score for the same draws.

``` r
one <- add_model_error(mod, method_cb(), rmsea = .05)
fit_indices(one, refit = TRUE)[, c("rmsea", "refit_rmsea")]
#>   rmsea refit_rmsea
#> 1  0.05  0.04770102
```

To **target** the refitted score during generation, supply
`fit = "refit"` to `add_model_error()`. Both conventions use the specified model's
degrees of freedom.

For constrained CFA, pass lavaan syntax and a named population correlation
matrix to `cfa_model()` and generate draws with `method_projected_tkl()`.

### Check a target pair before simulation

```r
m <- fa_model(matrix(.6, 8))
check_fit_pair(m, rmsea = c(.05, .06, .08), cfi = .95)
ggplot2::autoplot(fit_space(m)) + ggplot2::labs(title = "Population fit")
```

At RMSEA .05, this model's fixed population CFI ranges from .961 to .980.
An exact target of .95 is too low, but every matrix at that RMSEA passes a
CFI minimum of .95. The shaded range covers all correlation matrices under
fixed scoring. Individual generators can cover less. The projected TKL
curve shows which cutoff is stricter when the generating model stays fixed.

### Handle failures and large batches

By default an unsuccessful draw stops the call. Use `on_error = "keep"`
to retain its index, an NA matrix and a reason. Check
`fit_indices(x)$converged` before analyzing retained results.

For large studies, `walk_model_error()` sends one chunk at a time to
your callback. The callback can write each chunk to disk or summarize
it. Keep the callback free of random draws to reproduce an in-memory
batch from the same seed.

``` r
walk_model_error(mod, method_cb(), rmsea = .05, n = 12, chunk_size = 6,
                 callback = function(chunk) print(range(fit_indices(chunk)$.draw)))
#> [1] 1 6
#> [1]  7 12
```

### Estimate sample fit cutoffs

`dynamic_cutoffs()` estimates normal ML cutoffs and power for projected TKL
alternatives. The experimental `engine = "approx"` uses a chi-square model
that gives the same results across error concentrations.

### Migrate existing calls

The original `noisemaker()` interface remains available. The new API
requires a method and at least one target. Unlike a legacy best-effort
TKL call, the batch API treats a missed active target as a failed draw.

| Existing call or field | Batch equivalent |
|----|----|
| `noisemaker(mod, "TKL", .05)` | `add_model_error(mod, method_tkl(), rmsea = .05)` |
| `noisemaker(mod, "CB", .05)` | `add_model_error(mod, method_cb(), rmsea = .05)` |
| `noisemaker(mod, "WB", .05)` | `add_model_error(mod, method_wb(), rmsea = .05)` |
| `tkl_ctrl = list(NMinorFac = 20)` | `method_tkl(n_minor = 20)` |
| `draw$Sigma` | `x[[1]]` |
| `draw$rmsea` | `fit_indices(x)$rmsea` |

The fixed-epsilon TKL solver can change the distribution of minor
loadings relative to the older two-parameter optimization. For
compatibility, use the legacy function with
`tkl_ctrl = list(optim_type = "optim")`. Reuse a WB batch’s `x$method`
for the same model, target and fit convention to avoid recalibration.

### Using noisemaker alongside fungible

The [CRAN source for fungible
2.4.8](https://cran.r-project.org/src/contrib/fungible_2.4.8.tar.gz)
exports nine names also present here. Use `fungible::simFA()` for
population models and explicit calls such as `noisemaker::noisemaker()`
when you need the legacy interface. The batch interface has distinct
names.

See [NEWS](NEWS.md) for changes to the distribution of simulated errors
and [validation instructions](tools/README.md) for the reproducible
studies.
