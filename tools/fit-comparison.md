# Fixed and refitted population fit

The default remains fixed. All 210 generated correlation matrices had lower RMSEA after an exploratory factor analysis (EFA) refit. At the .05 setting the median paired decrease was .00466 for TKL and .00246 for CB. Specify the scoring convention in simulation reports. Refitting a draw changes what is being measured and leaves the generated matrix unchanged.

## Results

Each row summarizes the same draws under both scoring conventions. The final column is the median of within-draw differences, which can differ from subtracting the two displayed medians.

| Method | Setting | Draws | Median fixed RMSEA | Median refit RMSEA | Median decrease |
|---|---:|---:|---:|---:|---:|
| TKL | .03 | 27 | .03000 | .02727 | .00273 |
| TKL | .05 | 27 | .05000 | .04534 | .00466 |
| TKL | .08 | 27 | .08000 | .07208 | .00792 |
| CB | .03 | 19 | .03000 | .02871 | .00129 |
| CB | .05 | 19 | .05000 | .04754 | .00246 |
| CB | .08 | 19 | .08000 | .07578 | .00422 |
| WB | .03 | 24 | .03934 | .03092 | .00863 |
| WB | .05 | 24 | .06235 | .05196 | .01347 |
| WB | .08 | 24 | .11022 | .08462 | .02203 |

**WB uses uncalibrated precision** m = 1 / setting². These rows isolate the effect of scoring. They do not measure the accuracy of the package's default WB regression calibration. The small number of draws per cell makes the results exploratory.

## Design and scope

Three factors, equal items per factor, .60 loadings, .30 factor correlations and 50 TKL minor factors form the reference case. Item counts were 9, 15, 30, 60 and 120. At 15 items, additional profiles varied one setting at a time to .45 or .75 loadings, zero factor correlations, or five TKL minor factors. Each cell used three seeded draws except CB at 60 items, with one per target. The legacy MBESS implementation was capped at 60 items because a single dense duplication matrix at 120 items needs about 0.84 GB. The design weights 15-item models more heavily.

Both scores use the same EFA degrees of freedom. CB still uses the existing CFA loading pattern for generation. Each refit used the better converged ML solution from two deterministic starts. All 210 converged, with zero boundary flags. The tests independently checked representative draws from all three methods with lavaan. This does not establish global optimality. Exact fit, near-singular matrices, boundary cases, invalid inputs and infeasible constraints are tested separately.

## Cost and reproducibility

R 4.6.1 on Apple silicon with R's default BLAS. At 15, 60 and 120 items median scoring times were 1, 1 and 2 ms for fixed fit and 2, 18 and 126 ms for refitting. Times include validation and are approximate at millisecond resolution. The 120-item matrices occupied 115,416 bytes each. During the grid the R heap high-water marks were 265.4 MiB for nodes and 210.8 MiB for vectors. These are separate maxima, not process peak memory.

From the repository root with the package dependencies installed, run

```sh
Rscript --vanilla tools/compare-fit.R fit-comparison.csv
Rscript --vanilla -e 'testthat::test_local()'
Rscript --vanilla -e 'print(covr::package_coverage())'
```

Two runs reproduced every non-timing CSV field exactly. The CSV includes seeds, per-draw RMSEA and CFI, convergence, boundary flags, errors, warnings, elapsed time and matrix sizes.
