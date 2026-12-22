# Noisemaker formula verification

Lean 4.37.0 checked [NoisemakerML.lean](https://github.com/JustinKracht/noisemaker/blob/main/docs/lean/NoisemakerML.lean) with mathlib v4.37.0 (commit `b19a33db3379b26e9dd8e640ee93c4f0548fca0a`). The checked theorems depend on the standard Lean axioms `propext`, `Classical.choice`, and `Quot.sound`. There are no admitted proofs.

## What Lean checked

| Code | Result |
|---|---|
| `scale_direction()` in `R/cb.R` | The exact scalar ML discrepancy increases strictly along a nonzero admissible positive ray. A nonzero traceless error spectrum gives a unique positive scale at every positive fixed RMSEA target. |
| `fit_space()` in `R/fit_space.R` | Under zero trace, positive model degrees of freedom, and positive original independence discrepancy, the projected CFI equals κ/(κ + RMSEA²). A CFI minimum c in (0, 1] is equivalent to RMSEA at most √(κ(1 − c)/c). |
| `space_limits()` in `R/fit_space.R` | At fixed discrepancy, CFI decreases as the trace term increases. The candidate precision equation gives a scalar discrepancy-gap identity. Lean checks that this identity is sufficient for a global trace bound whenever the candidate is exactly feasible. |

The proof starts after the spectral reduction of the matrix equations. It assumes the exact trace constraint for the projected CFI calculation and the discrepancy-gap identity for the endpoint certificate. QR, Cholesky, floating-point root finding, and the computation of the candidate precision remain covered by numerical checks. The fixed-model guarantee also leaves the outcome of ML refitting open.

## Numerical reproduction

A fresh render of `studies/noisemaker-validation.Rmd` with `rerun = TRUE` matched all nine displayed tables in the archived report. Across the 3,200 archived projected draws, the largest absolute fixed RMSEA error was about 2.55 × 10⁻¹⁴ and the largest projected CFI error was about 7.69 × 10⁻¹⁴. All 4,500 containment checks passed, and the largest absolute difference from the independent scalar endpoint calculation was about 1.84 × 10⁻¹². The simulation estimates retain their Monte Carlo uncertainty.

## Recheck the proofs

With Lean 4.37.0 and Lake available, check out mathlib at tag `v4.37.0`. From that checkout run:

```sh
lake exe cache get Mathlib.Analysis.Calculus.Deriv.MeanValue \
  Mathlib.Analysis.Real.Sqrt Mathlib.Analysis.SpecialFunctions.Log.Deriv \
  Mathlib.Tactic.FieldSimp Mathlib.Tactic.Linarith Mathlib.Tactic.Ring
lake env lean -E warning /path/to/NoisemakerML.lean
```
