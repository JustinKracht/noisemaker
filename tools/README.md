# Reproduce the release checks

Run these commands from the repository root with the package imports, suggested test packages, pkgload and a C++ compiler installed. Keep study output outside the source tree. The long studies run independently of the package tests.

```sh
mkdir -p ../noisemaker-results
Rscript --vanilla tools/check-coverage.R
Rscript --vanilla tools/release-grid.R ../noisemaker-results/grid.csv
Rscript --vanilla tools/release-wb.R ../noisemaker-results/wb.csv
python3 tools/profile-workloads.py ../noisemaker-results
Rscript --vanilla tools/audit-fungible.R ../noisemaker-results/fungible.csv
```

## Interpret the results

* **Numerical grid.** Each of 60 cells uses a recorded seed, three correlated factors, .6 loadings and factor correlations of .3. Every returned matrix must be symmetric and positive definite with unit diagonal. Absolute RMSEA tolerances are 1e-6 for fixed fit and 1e-5 for refit. The grid covers TKL and CB, five item counts from 9 to 120, and three targets from .03 to .08. The fast tests also exercise CFI, constraints, dimensions, failures and seeded singleton, batch and streamed output.
* **WB.** Calibrate once per cell, then use an independent seed and the streaming API. Start with 2,000 draws and double up to 16,000 if needed. The order-statistic intervals split a 5% error budget across four planned looks per cell. Passing requires the entire interval within 2% of the requested median. This controls repeated inspection within a cell. No simultaneous guarantee across all 11 cells is implied. Nonpassing results exit with an error and remain in the CSV.
* **Performance.** Python 3.9 or newer on macOS or Linux launches a fresh R process for each workload. The Git history must include the original commit `68126c5` and the prior batch implementation `7b51b93`. These historical versions also require MBESS, MCMCpack and crayon. The worker reads the R sources of the historical versions directly. It installs the current version, which contains compiled code, into a temporary library. It warms up once, then times three runs at the same seed, including WB calibration once per batch. The original version loops over individual calls while retaining matrices. Timings include generation, diagnostics and matrix storage. Peak resident memory includes R, loaded packages, warmup and the three trials. Timings apply to the tested machine.
* **Profiles.** A separate run repeats each workload under Rprof. The CSV includes the top 20 functions by self time and all functions with at least half the inclusive time. Inclusive times overlap. Distinguish sampling percentages from the unprofiled elapsed times in workloads.csv. The 5th, 50th and 95th percentiles describe successful draws. Failures count unreturned or nonfinite scores. Misses count returned TKL and CB matrices outside tolerance. The original TKL solver can issue numerical warnings during candidate evaluation. The CSV records first-trial warning counts and messages.
* **Namespace audit.** The last command requires network access. It checks the CRAN source archive against the index MD5 and compares parsed R expressions and explicit exports with the two local source trees. It does not install or execute downloaded code. If fungible changes its source layout or version, inspect the results before drawing conclusions.

For an archival comparison of minor-factor distributions use `tools/compare-tkl.R`. The earlier `tools/validate-wb.R` and `tools/compare-fit.R` reproduce the earlier designs, which use different calibration and sampling rules. Use the release scripts above for current acceptance decisions.
