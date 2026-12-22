# Methods guide

A factor model implies a population correlation matrix, $\Omega$. To simulate
model error, we add an error matrix $E$ to obtain $\Sigma = \Omega + E$.
The methods differ in how they generate $E$ and how they use the target fit
indices.

## Generating a population correlation matrix {#workflow}

Suppose we have eight items that all load .6 on a single factor. We'll use
projected TKL to generate ten population correlation matrices with RMSEA .05.

```r
library(noisemaker)

set.seed(42)
model <- fa_model(matrix(.6, nrow = 8, ncol = 1))
draws <- add_model_error(
  model, method_projected_tkl(eps = .2),
  rmsea = .05, n = 10, on_error = "keep"
)

scores <- fit_indices(draws)
scores[, c(".draw", "rmsea", "cfi", "converged", "reason")]
```

By default, RMSEA and CFI compare each matrix with the generating model.
Use `fit_indices(draws, refit = TRUE)` to also see how well the model fits
after re-estimation. To target the refitted RMSEA during generation, set
`fit = "refit"` in `add_model_error()`. If a draw fails, the diagnostics
give its reason and the corresponding matrix contains missing values.

## Choosing a method

### Tucker, Koopman, and Linn (TKL) {#tkl}

`method_tkl()` reallocates a proportion of each item's unique variance to
minor common factors. The parameter `eps` determines how evenly the variance
is spread across those factors. Values near zero spread it fairly evenly.
Larger values concentrate more of it in the first few factors. You can
specify an RMSEA target, a CFI target, or both. With one target, the default
holds `eps` at .2 and solves for the reallocated proportion.
[Tucker, Koopman, and Linn (1969)](https://doi.org/10.1007/BF02290601).

### Cudeck and Browne (CB) {#cb}

`method_cb()` draws an error direction and projects out the component
that would change the maximum likelihood discrepancy to first order as
the model parameters vary. It then scales the error until the matrix
reaches the requested RMSEA, keeping the matrix positive definite.
[Cudeck and Browne (1992)](https://doi.org/10.1007/BF02295424).

### Projected TKL {#projected}

`method_projected_tkl()` starts with TKL minor-factor error, then projects and
scales it to the requested RMSEA. This lets us vary `eps` while holding
fixed population RMSEA constant. The generating model is a stationary point.
A refit can find a better solution, particularly at larger RMSEA targets.
For a confirmatory model, pass named population correlations and lavaan
syntax to `cfa_model()` so the projection uses the model's constraints.
[Refitting study](https://justinkracht.github.io/noisemaker/studies/projection.html).

### Wu and Browne (WB) {#wb}

`method_wb()` draws covariances from an inverse-Wishart distribution and
converts them to correlations. Calibration targets the median RMSEA across
draws. If you're generating several batches with the same model,
target, and fit convention, use `calibrate_wb()` once and pass the result
to `method_wb()`. [Wu and Browne (2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5439333/).

## Choosing RMSEA and CFI targets {#space}

```r
space <- fit_space(model, rmsea = c(.03, .05, .08), cfi = .95)
check_fit_pair(model, rmsea = .05, cfi = .95)
plot(space, draws = draws)
```

For this model, an RMSEA of .05 gives a fixed CFI between .961 and .980.
That rules out an exact CFI of .95, though every matrix in that range meets
a minimum of .95. The band in the plot covers all positive definite
correlation matrices scored against the generating model. The projected TKL
curve shows the CFI for one particular class of error directions.
[Fit-space study](https://justinkracht.github.io/noisemaker/studies/boundaries.html).

Along that curve, $\mathrm{CFI} = \kappa/(\kappa + \mathrm{RMSEA}^2)$,
where $\kappa$ is the model's discrepancy from independence divided by its
degrees of freedom. You can find it in `space$kappa`. For the eight-item
model above, `space$cutoffs` shows that the largest projected RMSEA that
meets a CFI minimum of .95 is about .0701.

### Projected CFI calculator {#cutoff-calculator}

<div class="row g-3">
  <div class="col-sm-4">
    <label class="form-label" for="kappa">κ</label>
    <input class="form-control" id="kappa" type="number" min="0.000001" step="any" value="0.04">
  </div>
  <div class="col-sm-4">
    <label class="form-label" for="rmsea-limit">RMSEA limit</label>
    <input class="form-control" id="rmsea-limit" type="number" min="0" max="1" step="any" value="0.05">
  </div>
  <div class="col-sm-4">
    <label class="form-label" for="cfi-cutoff">Minimum CFI</label>
    <input class="form-control" id="cfi-cutoff" type="number" min="0.000001" max="1" step="any" value="0.95">
  </div>
</div>

<p class="mt-3" id="calc-result" aria-live="polite">Projected CFI 0.9412. Maximum RMSEA meeting the CFI minimum 0.0459. The CFI minimum is stricter along the projected curve.</p>

<script>
(() => {
  const ids = ["kappa", "rmsea-limit", "cfi-cutoff"];
  const values = ids.map(id => document.getElementById(id));
  const output = document.getElementById("calc-result");
  const update = () => {
    const [k, r, c] = values.map(input => input.valueAsNumber);
    if (![k, r, c].every(Number.isFinite) || k <= 0 || r < 0 || r > 1 || c <= 0 || c > 1) {
      output.textContent = "Use a positive κ, an RMSEA limit from 0 to 1, and a minimum CFI greater than 0 and at most 1.";
      return;
    }
    const projected = k / (k + r * r);
    const limit = Math.sqrt(k * (1 - c) / c);
    const message = Math.abs(r - limit) <= 1e-8
      ? "The limits are equally strict along the projected curve."
      : r > limit
        ? "The CFI minimum is stricter along the projected curve."
        : "The RMSEA limit is stricter along the projected curve.";
    output.textContent = "Projected CFI " + projected.toFixed(4) +
      ". Maximum RMSEA meeting the CFI minimum " + limit.toFixed(4) + ". " + message;
  };
  values.forEach(input => input.addEventListener("input", update));
  update();
})();
</script>

## Estimating cutoffs and power {#cutoffs}

`dynamic_cutoffs()` estimates RMSEA and CFI cutoffs for a particular model
and sample size. The simulation engine refits normal samples under the
generating model to estimate cutoffs and under projected TKL alternatives
to estimate power. The faster chi-square approximation gives the same
result across values of `eps`. Use simulation to compare error
concentrations. [Dynamic cutoffs study](https://justinkracht.github.io/noisemaker/studies/cutoffs.html).

See the [vignette](https://justinkracht.github.io/noisemaker/articles/simulate-model-error.html)
for more examples and the [verification notes](https://justinkracht.github.io/noisemaker/lean.html)
to see which results were checked in Lean.
