# noisemaker 1.0.1

* Examples, tests and the vignette no longer need the suggested fungible
  package, and every exported function now documents its return value and
  has an example.

* The license is now stated as GPL (>= 3) without an extra file. The terms
  have not changed.

# noisemaker 1.0.0

* The ML discrepancy, TKL candidate, fit-space and Wu-Browne sampling
  routines are now compiled C++. Seeded results agree with the R versions
  up to rounding error. Installing from source requires a C++ compiler.

* Added `dynamic_cutoffs()` to estimate cutoffs and power using simulation
  or an experimental chi-square approximation.

* Added `method_projected_tkl()` with optional constrained continuous CFA
  via `cfa_model()` and a warning for large refit discrepancies.

* Added `fit_space()` and `check_fit_pair()` to assess fixed population
  RMSEA and CFI targets. The fit-space plots return ggplot2 objects.

## Migrating simulation studies

* Existing calls to `noisemaker()` continue to use fixed-model scoring.
  With `fit = "refit"`, generation uses a maximum-likelihood EFA refit
  with the original factor count. The two targets answer different
  questions. Use `evaluate_fit()` to measure either on an existing matrix.
* The default TKL solver now fixes epsilon at .2 for a single target
  within the supplied bounds. The former two-parameter search could reach
  the same RMSEA with different loadings. In the 15-item comparison,
  the median share of uniqueness assigned to minor factors changed from
  .2014 to .1170. To use the previous optimization strategy, specify
  `tkl_ctrl = list(optim_type = "optim")` in `noisemaker()`. Bounds,
  restart handling and singular candidate checks have also changed, so a
  historical seed alone does not reproduce an earlier release.
* CB uses analytic derivatives, a rank-aware projection and a bounded
  discrepancy solve. Fixed mode retains the original free loading pattern
  and EFA degrees of freedom. Refit mode projects on all EFA loading
  directions and verifies the returned score. Reusing the projection
  across draws and chunks preserves the random stream.
* WB calibrates the median after conversion to correlations. The new
  Bartlett sampler and calibration change the draws consumed under a
  seed. Reuse `calibrate_wb()` with the same model, target and fit mode.
  Existing `get_wb_mod()` regressions remain supported for fixed fit.
* Use `add_model_error()` and a method constructor to generate batches.
  Index them with `x[[i]]`, inspect `fit_indices(x)`, or use
  `walk_model_error()` for bounded memory. TKL target misses that return a
  legacy warning stop a batch by default. Set `on_error = "keep"` to
  retain failure reasons and missing slices without renumbering draws.
