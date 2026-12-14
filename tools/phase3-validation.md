# Phase 3 validation

Generation defaults to fixed-model fit for all three methods. Pass `fit = "refit"` to target the ML EFA score instead. This can require many more model fits. To measure both scores after generation, use `evaluate_fit()` twice on the same matrix.

## TKL

The default search fixes epsilon at .2 for a single target and solves for v. The joint search varies both parameters. The original optimizer is available through `tkl_ctrl = list(optim_type = "optim")` for fixed fit. Re-running an old seed with the new default can change both the matrix and subsequent random draws.

The comparison used seeds 1–100 for each condition, 15 items, three factors, loadings .6, factor correlations .3, and target RMSEA .05. The constrained condition allowed at most one absolute loading of .2 or more per minor factor. The solvers consume different random streams, so these are distribution summaries. The medians exclude failures.

| Solver | Constraint | Successful runs | Median v | Median largest absolute loading |
|---|---|---:|---:|---:|
| Prior optimizer | None | 100 | .2014 | .2252 |
| New default | None | 100 | .1170 | .2488 |
| Prior optimizer | Applied | 81 | .3069 | .2092 |
| New default | Applied | 98 | .1111 | .2280 |

The constrained default rejected 2,320 directions before successful draws. Two more runs exhausted the 100-draw limit. Rejections change the distribution. Check the diagnostics attribute and warnings for missed targets. Exhaustion does not prove infeasibility. The legacy GA path remains available for compatibility.

## CB

For a matched nine-item model and seed 42, the largest elementwise difference from MBESS was 4.91 × 10⁻⁷ or less. Gradient tests cover one-factor, orthogonal and correlated models. Both fit modes reached .05 for 120 items, where the earlier benchmark omitted CB due to its dense duplication matrix. The observed single-call times on this machine were .44 seconds for fixed and 1.51 seconds for refit. These are illustrative timings, not a speedup estimate.

## WB

The new Bartlett sampler supports fractional precision. Tests check its covariance mean and expected discrepancy. Reuse `calibrate_wb()` when the model, target and fit stay the same. Fresh validation draws were independent of the pilots. The grid covered fixed fit at 9, 15 and 30 items for .03, .05 and .08 targets and refit at 9 and 15 items for .05.

All 11 final order-statistic intervals for the median fell within ±2% of target. Nine cells used 2,000 draws each. The nine-item .08 fixed cell used 16,000 and the nine-item .05 refit cell used 8,000. The nominal 95% intervals were inspected at increasing sample sizes, so interpret them as simulation diagnostics rather than simultaneous confidence guarantees. Results apply to these seeded calibrations. Individual matrices vary.

## Reproduction

Run in the checkout with the package dependencies and suggested test packages installed. The first command measures package R line coverage from tests alone. The longer simulation studies run separately.

```sh
Rscript --vanilla tools/check-coverage.R
Rscript --vanilla tools/compare-tkl.R tkl-phase3.csv
Rscript --vanilla tools/validate-wb.R wb-phase3.csv
```

Local verification used R 4.6.1 on Apple silicon. The package check completed with status OK and 393 passing expectations, zero warnings, zero failures and zero skipped tests. Coverage was 100% across the package R files.
