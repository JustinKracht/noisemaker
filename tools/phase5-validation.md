# Noisemaker phase 5 validation

14 December 2026 · R 4.6.1 · Apple silicon macOS 15.5 · R BLAS and LAPACK 3.12.1

## Decision

Keep fixed-model fit as the default and retain the R implementation. All 60 numerical cases met the agreed tolerances. All 11 WB calibration cases passed the median criterion. The main improvement was to reuse the CB projection for an entire batch, including streamed chunks. A compiled extension has no demonstrated additional end-to-end benefit in these measurements.

## Numerical checks

TKL and CB each ran against 9, 15, 30, 60 and 120 items at target RMSEA .03, .05 and .08 under both scoring conventions. All 60 matrices were symmetric, had unit diagonals and passed Cholesky factorization. Each cell contains one seeded draw. The grid checks numerical behavior. It cannot estimate rare failure probabilities.

| Method | Largest fixed error | Largest refit error |
|---|---:|---:|
| TKL | 9.26e-12 | 6.04e-12 |
| CB | 9.82e-9 | 4.78e-7 |
| Allowed | 1e-6 | 1e-5 |

The largest CB errors occurred at 120 items and .08 RMSEA. At that size and target the discrepancy is 43.41, near the numerical boundary for some projected directions. The solver checks the returned matrix and can reject other directions. The fast tests additionally cover CFI alone, joint targets, extreme bounds, loading constraints, exact fit, seeded reproducibility and failure retention.

## WB distribution validation

Independent pilots and validation seeds produced 28,000 fresh validation matrices with no failed draws. All 11 intervals for median RMSEA were inside the relative ±2% target bands. Observed medians ranged from 1.45% below target to 0.61% above it. Fixed fit used 9, 15 and 30 items at all three targets. Refit used 9 and 15 items at .05.

The 9-item fixed .03 case needed 8,000 draws. Its median was .029565 and interval was [.029439, .029699], within [.0294, .0306]. The other ten cases needed 2,000 draws each. The intervals account for four planned checks within each cell at a 5% overall error budget per cell. These findings apply to the tested calibrations. They do not imply that every pilot seed passes or that each draw hits the median.

## End-to-end timings

Elapsed seconds are medians of three warm runs at the same seed. The comparison with phase 4 isolates the projection change. Each timed process retains its matrix array. The memory measurement includes the R process, warmup, loaded libraries and all timed runs.

| CB workload | Phase 4 seconds | Phase 5 seconds | Speedup | Peak RSS before / after (MiB) |
|---|---:|---:|---:|---:|
| 15 items, 25 draws, fixed | .050 | .019 | 2.6× | 90 / 92 |
| 60 items, 20 draws, fixed | .564 | .072 | 7.8× | 196 / 180 |
| 120 items, 3 draws, fixed | 1.147 | .400 | 2.9× | 275 / 233 |
| 15 items, 60 draws, refit | .270 | .104 | 2.6× | 102 / 99 |

Before reuse, building and applying the projection accounted for 83% of inclusive sampled time at 60 items. Tests verified that a single projection covers all chunks and yields the same seeded matrices and final RNG state as calling CB repeatedly in both fit modes. In refit workloads, the existing ML fitter accounted for about 74% of TKL and 70% of WB sampled time. Replacing it would require separate numerical validation. No custom fitter was introduced.

At 15 items, the original checkout (68126c5) took 1.545 seconds for 100 TKL draws, 1.164 seconds for 25 CB draws and .292 seconds for 250 WB draws. The new API took .159, .019 and .288 seconds respectively. The WB timing ranges overlap. TKL's default epsilon rule and WB's calibration changed, so historical comparisons measure different simulation procedures. The original TKL workload emitted 27 numerical warnings and returned two scores outside tolerance. None of the current workloads emitted warnings, failed or missed a per-draw target. WB is assessed separately by median.

## Compatibility and reproduction

The [CRAN source for fungible 2.4.8](https://cran.r-project.org/src/contrib/fungible_2.4.8.tar.gz) shared nine explicit exports with noisemaker. Their parsed source matched 68126c5 and differed from the current checkout. Use explicit namespaces for overlapping names. No upstream changes or deprecations are part of this work.

The source tree contains the [reproduction commands](README.md). The data files are grid.csv, wb.csv, workloads.csv, profile.csv and fungible.csv. The historical performance comparison needs the Git checkout with commits 68126c5 and 7b51b93. The current R code corresponds to c5caca4.
