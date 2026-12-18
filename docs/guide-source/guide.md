---
title: "Simulating model error with Noisemaker"
subtitle: "A step-by-step guide to the methods, the math, and the evidence"
lang: en
---

# Start here {#start}

A factor model gives you an ideal population correlation matrix. Noisemaker lets you change that matrix in a controlled way so you can study what happens when the model is only approximately right. You can ask for a particular amount of error, choose how that error is spread across items, or study how often a sample fit index detects it.

Those questions operate at three different levels. **Fixed population fit** compares the perturbed matrix with the original model. **Refitted population fit** allows the model to adapt to the perturbed matrix. **Sample fit** adds sampling variability and fits again. An RMSEA of .05 can refer to any of these levels. The distinction matters throughout this guide.

| If you want to… | Start with… | What the method controls |
|---|---|---|
| Add minor factors and target RMSEA, CFI, or both | [TKL](#tkl) | The proportion of uniqueness reassigned to minor factors, with optional loading limits |
| Target RMSEA while removing first-order changes in fit along model directions | [Cudeck–Browne](#cb) | A directly generated matrix perturbation |
| Start with minor-factor error and still remove those first-order changes | [Projected TKL](#projected) | Error concentration and fixed RMSEA, with optional EFA or CFA refit checks |
| Draw from a distribution of plausible populations | [Wu–Browne](#wb) | The median RMSEA across draws |
| Check which population RMSEA and CFI values can coexist | [Fit space](#space) | The full range under fixed scoring and a reference curve for projected TKL |
| Estimate sample cutoffs and power for a specific design | [Dynamic cutoffs](#cutoffs) | One false-alarm threshold per fit index and power under a specified alternative |

The generator names connect to three lines of research. [Tucker, Koopman, and Linn (1969)](#ref-tkl) used minor common factors to make simulated correlations more realistic. [Cudeck and Browne (1992)](#ref-cb) worked from a perturbation designed around the discrepancy and fitted parameters. [Wu and Browne (2015)](#ref-wb) treated model error as a random effect. The rebuild adds new controls and calculations around those ideas. The report identifies those package-specific choices as they appear.

# Population models and fit {#fit}

## Build the matrix the model expects

Suppose there are $p$ items and $k$ factors. A loading $\lambda_{ij}$ tells you how strongly item $i$ responds to factor $j$. Put the loadings in a $p\times k$ matrix $\Lambda$. Use $\Phi$ for the correlations among the factors, and $\Psi$ for the diagonal matrix of item-specific variances, called *uniquenesses*. Then

$$
\Omega = \Lambda\Phi\Lambda^\top+\Psi.
$$

Here is how to read that multiplication.

1. Row $i$ of $\Lambda$ lists the loadings for item $i$. Combining rows $i$ and $j$ through $\Phi$ gives the covariance that the factors explain between those two items.
2. With $i=j$, the same calculation gives the variance the factors explain for one item. Call it $h_i^2$, the communality.
3. The modeled items have variance one, so the remaining variance is $u_i=1-h_i^2$. Put those $u_i$ values on the diagonal of $\Psi$. The resulting $\Omega$ has a unit diagonal. For two items that both load .60 on a single standardized factor, their modeled correlation is $.60\times .60=.36$, and each item has uniqueness $.64$.

`fa_model()` builds this reference model. `as_fa_model()` also accepts a loading matrix or a compatible model from `fungible::simFA()`. `cfa_model()` takes a named population correlation matrix and a confirmatory model. It uses `lavaan` to check that the model reproduces that matrix, and records which small changes the model allows. Its use in projection is explained in [the CFA section](#cfa). [Jöreskog (1969)](#ref-joreskog) gives the classical ML formulation with fixed and free factor parameters. [Rosseel (2012)](#ref-lavaan) describes the fitting software used here.

## Measure the gap with normal maximum likelihood

Let $S$ be the population correlation matrix after adding error. Let $P=\Omega^{-1}$ be the *precision matrix*, the inverse of the model correlation matrix. To understand the maximum-likelihood (ML) discrepancy, imagine many observations from a normal population with covariance $S$. If we score those observations using a covariance $\Omega$, their average negative twice log-likelihood, up to a constant, is $\log\det(\Omega)+\operatorname{tr}(PS)$. The log determinant comes from the normal density's normalization. The trace is the expected quadratic term. A trace is the sum of a matrix's diagonal, so taking the expectation of $x^\top P x$ adds up the covariances weighted by the entries of $P$.

Now give the scoring model its best unrestricted reference for these same data, the matrix $S$ itself. Its quadratic term is $\operatorname{tr}(S^{-1}S)=\operatorname{tr}(I)=p$. Subtract that reference score. The remaining discrepancy is

$$
F(S,\Omega)=
  \underbrace{\operatorname{tr}(PS)-p}_{\text{change in quadratic term}}
  +\underbrace{\log\det(\Omega)-\log\det(S)}_{\text{change in log determinant}}.
$$

At $S=\Omega$, both differences vanish. The discrepancy is nonnegative. One way to see this is to measure $S$ in coordinates where $\Omega$ becomes the identity. If the eigenvalues of $S$ in those coordinates are $x_i>0$, the discrepancy is a sum of $x_i-1-\log x_i$. The curve $\log x$ lies below its tangent $x-1$ at one, so each term is nonnegative.

::: {.callout}
**What makes a matrix usable?** A positive definite matrix gives strictly positive variance to every nonzero weighted sum of the items. That property makes its inverse and log determinant usable. The package checks it via Cholesky factorization, which writes a matrix as a triangular factor times its transpose.
:::

The implementation uses this factorization to keep the computation stable near perfect fit. Write $S=U^\top U$ and $\Omega=V^\top V$. Solving triangular equations gives $A=V^{-\top}U^\top$. Then $\operatorname{tr}(PS)=\sum_{ij}A_{ij}^2$, while $\log\det S-\log\det\Omega=2\sum_i\log A_{ii}$. If $A_{ii}=1+\delta_i$, combine the diagonal contribution as $\delta_i^2+2[\delta_i-\log(1+\delta_i)]$. The code evaluates the log with `log1p()` near zero and sums the off-diagonal squares separately. Combining those terms avoids subtracting a large trace and a large constant near $S=\Omega$.

## Turn discrepancy into RMSEA and CFI

- **Population RMSEA** divides $F$ by the model degrees of freedom $d$, then takes a square root. Therefore a target RMSEA $r$ is equivalent to a target discrepancy $f=dr^2$. In a regular EFA model, there are $p(p+1)/2$ distinct covariance entries and $pk+p-k(k-1)/2$ effective model parameters. The subtraction in the parameter count accounts for rotations that leave the same covariance. The difference gives $d=[(p-k)^2-p-k]/2$. CFA uses the degrees of freedom of its specified and constrained model. RMSEA's approximation-error interpretation comes from [Steiger (1990)](#ref-steiger) and [Browne and Cudeck (1992)](#ref-rmsea).
- **Population CFI** compares the model discrepancy with that of a model that treats the items as independent. For unit-variance data this baseline uses $I$. Its quadratic term equals $p$, so its discrepancy is $B=-\log\det S$. The population score here is $1-F/B$ when $B>0$. Thus $F=.05$ and $B=.50$ give CFI $.90$. This fixed population score can be negative if $F>B$ and is undefined at $S=I$. Sample CFI uses a floor and a denominator adjustment explained in [dynamic cutoffs](#cutoffs). [Bentler (1990)](#ref-cfi) motivates CFI through relative reductions in noncentrality.

## Decide whether to fit again

With `fit = "fixed"`, `evaluate_fit()` scores $S$ against the generating $\Omega$. This is the default and preserves the previous scoring convention. With `fit = "refit"`, it scores the same $S$ against estimated parameters. The EFA refit preserves the number of factors, uses `stats::factanal()` from two deterministic uniqueness starts, retains the better converged solution, and bounds uniquenesses below at .005. With CFA it refits the specified model in `lavaan`. A fitted solution can depend on the optimizer and the constraints. [R's factor analysis documentation](#ref-factanal) describes the EFA optimizer.

In an earlier comparison, all 210 generated matrices in the grid had lower RMSEA after EFA refitting. At the .05 setting the paired median decreases were .00466 for TKL and .00246 for CB. WB in this comparison used raw precision $1/.05^2$, and its paired median decrease was .01347. The later WB calibration study addresses a different question. These are observations from the tested models and seeds. An ideal global refit can only improve or preserve the discrepancy if the generating parameters are admissible. A numerical refit may fail or stop at a local solution.

# TKL with target fit indices {#tkl}

**Use `method_tkl()` when the minor loadings themselves matter or when you want to target CFI.** The Tucker–Koopman–Linn construction adds minor common factors after the major factors have already accounted for their share of each item's variance. Noisemaker controls how much of each item's uniqueness the minor factors receive, then searches for an RMSEA or CFI target. This search is a package implementation built around the minor-factor idea. [Tucker, Koopman, and Linn (1969)](#ref-tkl)

## From random loadings to a correlation matrix

1. Draw a provisional standard normal loading $Z_{ij}$ for item $i$ on minor factor $j$. Treat these minor factors as independent of each other and of the major factors.
2. Set $A_{ij}=Z_{ij}(1-\epsilon)^{j-1}$. The multiplier is one in the first column and shrinks in later columns as $\epsilon$ increases. At $\epsilon=0$, all columns get equal weight. At $\epsilon=1$, only the first remains.
3. Give item $i$ a budget of $v u_i$ from its original uniqueness $u_i$. Multiply its provisional row by $\sqrt{v u_i/\sum_j A_{ij}^2}$. Squaring this multiplier and summing the new squared loadings cancels the old sum, leaving exactly $v u_i$.
4. Put the scaled rows in $W$. Then $(WW^\top)_{ij}$ is the covariance the minor factors add between items $i$ and $j$. On the diagonal, $WW^\top$ allocates $v u_i$. Lower the original uniqueness from $u_i$ to $(1-v)u_i$ to keep the item's total variance at one.

Putting the pieces together gives

$$
S(v,\epsilon)=\Lambda\Phi\Lambda^\top
             + WW^\top
             + (1-v)\Psi .
$$

As long as $0\le v<1$ and all uniquenesses are positive, the diagonal term remains positive definite and the two factor terms contribute nonnegative variance. The implementation leaves a numerical cushion below $v=1$. For an exact target of RMSEA zero, it uses $v=0$ provided the bounds allow it.

## From a target to a search

For a fixed random direction and $\epsilon$, the loading scale is proportional to $\sqrt v$, so the minor covariance is proportional to $v$. Let $W_1$ denote the loadings from the same construction with $v=1$. Then $S(v)=\Omega+vE_0$, where $E_0=W_1W_1^\top-\Psi$. Its diagonal is zero. This means a single-target search can vary one number while the underlying direction stays fixed.

- **Fixed RMSEA alone.** By the [one-dimensional discrepancy derivation](#scale), fixed ML discrepancy strictly increases on a nonzero admissible ray. Starting and ending scores bracket a root when they fall on opposite sides of the target. The default fixes $\epsilon=.2$ within its allowed bounds, unless you specify another value, and solves for $v$.
- **CFI alone or refitted RMSEA.** These scores can behave differently along the same ray. The solver checks a 17-point grid for the first valid pair of neighboring values on opposite sides of the target, then solves inside that interval. When it cannot bracket a root it keeps the best finite grid candidate and checks the final tolerance. A scan can miss a root between grid points.
- **Joint RMSEA and CFI.** The solver varies both $v$ and $\epsilon$. It computes the gap for each index, divides the RMSEA gap by the target and the CFI gap by one minus the target, and squares both. Those divisors measure errors relative to the requested departure from perfect fit. At an exact-fit target the corresponding divisor is one. The loss is the weighted average of the two squared gaps. A bounded optimizer refines three promising starts selected from a grid and starting candidates, including an RMSEA-matched start. Different parameters or different directions can give the same indices.

An optional loading rule caps how many absolute loadings per minor factor can reach a threshold. When a draw violates the rule, the default solver discards that direction and tries another. This changes the distribution of retained draws. The batch interface reports target misses and exhausted retries as failures. The older `optim` and genetic-algorithm paths are still available through the single-draw legacy interface for fixed scoring.

## What the checks found

The solver comparison used 100 seeds in each condition, with 15 items, three factors, .60 loadings, .30 factor correlations, and target RMSEA .05. The constrained run allowed at most one absolute loading of .20 or more per minor factor.

| Search | Loading constraint | Successful runs | Median $v$ | Median largest absolute minor loading |
|---|---|---:|---:|---:|
| Prior optimizer | None | 100/100 | .2014 | .2252 |
| Current default | None | 100/100 | .1170 | .2488 |
| Prior optimizer | Applied | 81/100 | .3069 | .2092 |
| Current default | Applied | 98/100 | .1111 | .2280 |

The medians use successful runs. Matching RMSEA allowed different loading patterns. The new constrained default rejected 2,320 directions on its way to successful draws, and two seeds exhausted their limits. The results compare distributions of runs because the solvers consume random numbers differently. In the later release grid, the largest absolute TKL RMSEA error was $9.26\times10^{-12}$ for fixed scoring and $6.04\times10^{-12}$ for refit, across the tested sizes and targets. See [validation and reproduction](#reproduce).


# Cudeck–Browne and the shared scale solver {#cb}

**Use `method_cb()` when the discrepancy is the target and you can work directly with an error matrix.** Cudeck and Browne asked how to construct a population that gives a chosen discrepancy at a chosen minimizer. Noisemaker's CB implementation computes the first-order constraints analytically, projects a random direction into the space that satisfies them, and scales it within the positive definite interval. A first-order check establishes stationarity. Establishing that the point is the global minimizer needs more. [Cudeck and Browne (1992)](#ref-cb)

## Derive the first-order constraint

Write $S=\Omega+E$, where $E$ is a symmetric error matrix with zero diagonal. Freeze $S$ and ask what happens to its score if we change the *fitted* matrix from $\Omega$ to $\Omega+tA$. The symmetric matrix $A$ gives the rate at which the fitted covariance changes as we move one parameter or a combination of parameters. At $t=0$:

1. The derivative of the inverse is $-PAP$. To see the sign, differentiate $(\Omega+tA)(\Omega+tA)^{-1}=I$. The change in the first factor is $A$. The change in the second factor must cancel it, giving $-PAP$ after multiplication by $P$.
2. The derivative of the log determinant is $\operatorname{tr}(PA)$. Factor out $\Omega$, leaving $I+tPA$. To first order, the determinant of that second factor is $1+t\operatorname{tr}(PA)$, and the logarithm keeps the same linear term.
3. Apply these two changes to $F$ and insert $S=\Omega+E$. The resulting derivative is

$$
\begin{aligned}
-\operatorname{tr}(PAP S)+\operatorname{tr}(PA)
&=-\operatorname{tr}(PAP\Omega)-\operatorname{tr}(PAP E)
  +\operatorname{tr}(PA)\\
&=-\operatorname{tr}(PAP E).
\end{aligned}
$$

The cancellation uses $P\Omega=I$. For stationarity, this final trace must be zero for every allowable $A$. Each condition is linear in $E$, and multiplying $E$ by any scalar preserves the zero. This is why Noisemaker can choose a *direction* first and choose the size of the final error later. For background on the matrix derivatives see [Petersen and Pedersen (2012)](#ref-matrix).

## Project a random direction

Noisemaker forms derivative directions by differentiating $\Lambda\Phi\Lambda^\top+\Psi$. For example, changing one loading adds terms from changing $\Lambda$ on the left and $\Lambda^\top$ on the right. Changing one uniqueness adds a single diagonal entry. For CB, the package describes the error using its distinct entries and solves the linear orthogonality conditions with a rank-aware QR factorization.

Think of QR as finding independent axes for all the constraints. Some original axes can be redundant, as when a parameter change produces the same first-order covariance movement as another combination of changes. Project the random vector onto those independent axes and subtract that projection. What remains satisfies the constraints. The fixed CB mode uses the legacy nonzero loading pattern for its loading directions and EFA degrees of freedom for scoring. The refit mode includes all EFA loading directions and then evaluates the generated matrix with an EFA refit.

## Scale the error without crossing the boundary {#scale}

Let $E$ now stand for the chosen direction and $S(t)=\Omega+tE$ for a population at scale $t\ge0$. Write $\Omega=V^\top V$ and let $H=V^{-\top}EV^{-1}$. This change of coordinates maps the reference covariance to the identity and gives

$$
V^{-\top}S(t)V^{-1}=I+tH.
$$

1. **Find how far the scale can go.** If $\lambda_i$ is an eigenvalue of $H$, then $1+t\lambda_i$ is an eigenvalue of $I+tH$. The covariance remains positive definite while every factor is positive. A negative eigenvalue imposes a ceiling, and the most negative one gives the first boundary $t_{\max}=-1/\min_i\lambda_i$. A nonzero symmetric error with zero diagonal has both positive and negative directions, since its eigenvalues sum to zero. An invertible change of coordinates preserves the existence of those directions.
2. **Compute discrepancy along the ray.** The trace term becomes the sum of the $t\lambda_i$ values. The determinant ratio $\det S(t)/\det\Omega$ is the product of the positive factors $1+t\lambda_i$. The logarithm turns that product into a sum.

$$
F(t)=\sum_i\left[t\lambda_i-\log(1+t\lambda_i)\right].
$$

3. **Check that the target has one crossing.** Differentiate one term. The derivative is $\lambda_i-\lambda_i/(1+t\lambda_i)$. With the terms over a common denominator the numerator becomes $t\lambda_i^2$. Therefore

$$
F'(t)=t\sum_i\frac{\lambda_i^2}{1+t\lambda_i}>0
\qquad(0<t<t_{\max},\ E\ne0).
$$

At zero the discrepancy is zero. As $t$ tends to the first boundary, a log argument tends to zero and the corresponding negative log grows without bound. The other summands are nonnegative. A continuous, strictly increasing function running from zero to arbitrarily large values crosses each positive target $dr^2$ exactly once.

4. **Solve inside a safety margin.** The R solver brackets a root just below the positive definite boundary. It may reject a target beyond that safe numerical interval even though the exact math has a solution. It scores the returned matrix in the requested fit mode and reports a miss if the error is outside tolerance. In refit mode this is a check after scaling. The root equation itself uses fixed discrepancy.

![A toy discrepancy curve with a single crossing at discrepancy 0.50 before the positive definite boundary at scale 2.](root.png)

*Figure 1. A two-eigenvalue example with $\lambda_1=.5$ and $\lambda_2=-.5$. The linear terms cancel, so $F(t)=-\log(1-t^2/4)$. The target .50 is reached at $t\approx1.25$. This example illustrates the scale calculation.*

## What the checks found

A matched nine-item case differed from the MBESS CB implementation by at most $4.91\times10^{-7}$ per matrix entry. In the later release grid, CB reached the chosen targets through 120 items, with worst absolute RMSEA errors of $9.82\times10^{-9}$ for fixed scoring and $4.78\times10^{-7}$ for refit. The largest errors were at 120 items and RMSEA .08. One seeded draw per test cell gives a numerical check and limited information about failure rates.

The projection depends on the model and fit convention, so it can be reused. On one 60-item workload with 20 fixed-score draws, median elapsed time fell from .564 s to .072 s after reuse, roughly 7.8 times faster. The comparison held the draw sequence fixed. The package tests check that reuse and streaming preserve the random number stream when the callback uses no random numbers.

# Projected TKL and constrained CFA {#projected}

**Use `method_projected_tkl()` when you want the shape of minor-factor error and direct control of fixed RMSEA.** The method starts with a TKL direction. It removes the portion that would give the model an immediate direction of improvement, then uses the same scale solver as CB. Epsilon still controls concentration at the start. After projection and scaling, the output has no single interpretable proportion $v$ of residual variance assigned to the minor factors. The method combines ideas from [Tucker, Koopman, and Linn (1969)](#ref-tkl) and [Cudeck and Browne (1992)](#ref-cb).

## Project in the geometry of the ML score

1. **Start with a TKL pattern.** Use the [TKL loading construction](#tkl) with the item uniquenesses as the row budgets for the provisional direction. Take $W_1W_1^\top$, then zero its diagonal. Call that starting matrix $E_0$. The final scale will be calculated after the projection.
2. **Measure direction in model units.** Define $H(A)=V^{-\top}AV^{-1}$, and likewise $H(E)$. Since $P=V^{-1}V^{-\top}$, cyclically moving factors inside a trace gives $\operatorname{tr}(PAP E)=\operatorname{tr}\{H(A)H(E)\}$. A cycle keeps the order of factors and moves the first one to the end. The condition from the ML derivative is now an ordinary matrix inner product in these coordinates. With the conventional factor $1/2$, it is the Gaussian Fisher inner product.
3. **Turn each symmetric matrix into a vector.** Keep the lower triangle, including the diagonal. A symmetric off-diagonal pair contributes twice to the full inner product, while a diagonal entry contributes once. Multiply each retained off-diagonal entry by $\sqrt 2$. When two packed vectors are multiplied entry by entry, those factors multiply to two. Their dot product now equals the full matrix inner product.
4. **Subtract the part along the model directions.** Let $x$ be the packed, whitened starting error. Form the same vectors for all allowed model directions and choose an orthonormal basis $Q$ for their span. The numbers $Q^\top x$ are the coordinates of $x$ along those unit axes. Multiplying by $Q$ maps those coordinates back into the original packed space. The residual $z=x-QQ^\top x$ is perpendicular to every model direction, because $Q^\top Q=I$ and therefore $Q^\top z=0$.
5. **Return to item coordinates.** Undo the off-diagonal weighting, rebuild the symmetric matrix $H$ from $z$, and set $E=V^\top H V$. QR finds the closest admissible direction to the start in the chosen Fisher metric. A negligible residual leaves no useful direction. Otherwise [scale the direction](#scale) to the requested RMSEA.

## Why the diagonal and trace vanish in EFA

There are two useful consequences of projecting against the full EFA tangent space.

- **Unit variances.** Define $G=PEP$. A free uniqueness changes only one diagonal entry of the fitted matrix, so stationarity implies $G_{ii}=0$ for every item. Varying every loading gives $G\Lambda\Phi=0$. Since $\Phi$ is invertible, $G\Lambda=0$. Symmetry gives $\Lambda^\top G=0$ as well. Now expand $E=\Omega G\Omega$ using $\Omega=\Lambda\Phi\Lambda^\top+\Psi$. Every term that contains $\Lambda$ beside $G$ disappears. The remaining term is $\Psi G\Psi$, whose diagonal entries are $u_i^2G_{ii}=0$.
- **Zero trace in model units.** Rescaling an item is an allowed first-order covariance change in the unrestricted EFA model. If $D$ is any diagonal matrix of small scale changes, the derivative of $(I+tD)\Omega(I+tD)$ at zero is $A=D\Omega+\Omega D$. Inserting this direction into $\operatorname{tr}(PAP E)=0$ gives $2\operatorname{tr}(DPE)=0$, using symmetry and $P\Omega=I$. Since $D$ can pick out any item, every diagonal of $PE$ is zero. Summing those entries gives $\operatorname{tr}(PE)=0$. This identity determines the projected CFI at a given fixed RMSEA.

## Which directions can a CFA use? {#cfa}

In a confirmatory factor model, a loading can be fixed, two loadings can be tied, or an item can explicitly load on two factors. These restrictions control the directions available to a refit. Noisemaker builds that information from the derivative matrix exported by `lavaan` and from the equality-constraint derivatives. [Jöreskog (1969)](#ref-joreskog) · [Rosseel (2012)](#ref-lavaan)

1. Let $\theta$ collect the model parameters and let $\Delta$ map a small change $b$ in those parameters into the resulting change in the packed covariance, $\Delta b$. For example, if two loadings are tied, they cannot change independently.
2. For explicit smooth equalities $h(\theta)=0$, the derivative condition is $h'(\theta)b=0$. In the simple case $h=\theta_1-\theta_2$, this says $b_1-b_2=0$, so the loadings move together. Let $N$ have columns forming a basis for all such allowed parameter changes. Then the columns of $\Delta N$ span the permitted covariance directions. Without an additional equality restriction, use the free derivatives directly.
3. A constrained model may lack item-rescaling directions. The code therefore adds the constraints $\operatorname{tr}H=0$ and $(V^\top H V)_{ii}=0$. The first uses the inner product with $I$. For the second, let $v_i$ be column $i$ of $V$. The diagonal entry is $v_i^\top H v_i=\operatorname{tr}(H v_i v_i^\top)$. Projecting against the packed vectors for $I$ and $v_i v_i^\top$ makes the two conditions explicit.
4. For inequalities the projection uses both parameter directions and the refit enforces the inequalities. At a boundary this can impose a stronger restriction than required by the feasible one-sided changes. Boundary inference needs separate treatment.

The constructor is for regular, identified, single-group continuous covariance models with positive degrees of freedom and positive residual variances. It checks reproduction of the supplied population within $10^{-6}$. CFA generation in the batch API uses projected TKL. Its reported degrees of freedom come from the specified CFA.

## What happened when the populations were refitted?

The paired study used ten items, two correlated factors, primary loadings .55, one cross-loading of .20, and factor correlation .30. The same population was examined with 26-df EFA and 34-df CFA. The CFA tied the first primary loading on each factor. The design crossed four RMSEA targets (.03, .06, .10, .15) with four epsilon values (0, .2, .5, 1), using 100 paired starting directions per condition.

- All **3,200 fixed scores** reached their targets. The largest absolute RMSEA error was $2.55\times10^{-14}$, and the largest error in the projected CFI formula was $7.69\times10^{-14}$.
- At .03 and .06 all **1,600 refits** matched within $10^{-6}$. At .10 there were nine misses, all in EFA at $\epsilon=1$. At .15 and $\epsilon=1$, EFA missed 98 of 100 and CFA missed 14 of 100. The one outright refit failure occurred in EFA at .15 and $\epsilon=.2$.
- At .06, raising epsilon from 0 to 1 raised the mean share of squared error in the leading positive eigenvalue from .36 to .76 in EFA and from .32 to .74 in CFA. This share is the largest positive eigenvalue squared divided by the sum of all squared eigenvalues of $E$. Scaling $E$ cancels from the ratio.

![Heatmaps of refit misses for CFA and EFA. Almost all misses occur at target .15. At epsilon 1 and this target there are 14 misses for CFA and 98 for EFA.](refit.png)

*Figure 2. Misses out of 100 attempted refits. An asterisk marks the cell with one failed fit in addition to the displayed misses. A miss means an absolute error greater than $10^{-6}$.*

The package warns when $dr^2$ exceeds 30% of the generating model's independence discrepancy. The study had 283 misses and one failure among 800 flagged attempts and nine misses among 2,400 unflagged attempts. The warning is exploratory. The ratio stayed constant within each model and target even as misses changed with epsilon. This is a practical example of stationarity leaving second-order behavior and global optimality open. Use `fit = "refit"` to check realized refit scores, and retain failed attempts when estimating failure frequencies.


# Wu–Browne and median calibration {#wb}

**Use `method_wb()` when error should vary from one simulated population to the next.** Wu and Browne model adventitious error as a random effect in the covariance matrix. Noisemaker draws from an inverse-Wishart distribution centered in scale around the model and converts the result to correlations. `calibrate_wb()` chooses a precision for which the *median* RMSEA is close to the target. Individual draws vary around it. [Wu and Browne (2015)](#ref-wb)

## Draw a random covariance

Let $m$ denote the precision. Larger $m$ makes the covariance concentrate more tightly around $\Omega$. First construct a lower triangular matrix $A$. Below its diagonal, draw independent standard normals. The $i$th diagonal entry is the square root of a chi-square draw with $m+1-i$ degrees of freedom. Then $AA^\top$ has a Wishart distribution with $m$ degrees of freedom and identity scale. This is the Bartlett decomposition. It also allows fractional $m$ because the chi-square variables can be drawn with positive noninteger degrees of freedom. The package uses $m\ge p$. [Wishart (1928)](#ref-wishart) · [Muirhead (1982)](#ref-muirhead)

Next let $V^\top V=\Omega$, solve $AX=V$, and return

$$
C=mX^\top X
  =mV^\top A^{-\top}A^{-1}V
  =mV^\top(AA^\top)^{-1}V .
$$

Inverting the Wishart factor gives the inverse-Wishart draw with scale $m\Omega$. Solving the triangular system computes it without an explicit matrix inverse. For $m>p+1$, the covariance mean is $m\Omega/(m-p-1)$. As $m$ grows, that multiplier approaches one. Finally, standardize the draw using $S_{ij}=C_{ij}/\sqrt{C_{ii}C_{jj}}$. Each diagonal entry becomes one, and positive definiteness is preserved by the invertible rescaling. The correlation transformation also changes the discrepancy distribution, which is why the median is calibrated after standardization.

## Choose the precision by observing pilot draws

The fixed-score initializer uses the expected *covariance* discrepancy before standardization. It is a starting guess. Its trace contribution follows from the mean above: $\operatorname{tr}(P\,\mathbb E[C])-p=p(p+1)/(m-p-1)$. To get the log part, note that
$\log\det C=p\log m+\log\det\Omega-\sum_i\log A_{ii}^2$.
A chi-square with $\nu$ degrees of freedom has expected log $\psi(\nu/2)+\log 2$, where $\psi$ is the digamma function. Inserting $\nu=m+1-i$ yields

$$
\mathbb E[F(C,\Omega)]
 = \frac{p(p+1)}{m-p-1}
   +\sum_{i=1}^p\left[\psi\!\left(\frac{m+1-i}{2}\right)-\log(m/2)\right].
$$

The initializer approximately solves for this expectation at the target $dr^2$. For numerical stability it uses a large-precision approximation at very small targets. The refit initializer starts at $1/r^2$ with a lower safeguard of $p+2$. The main algorithm then proceeds as follows.

1. **Draw and score a pilot.** Convert each covariance to correlations and compute its RMSEA using the selected fit convention. Sort the scores. Use their median as the current estimate and select two ranks around the sample midpoint using a binomial distribution with probability 1/2. These order statistics give an approximate 95% interval for a population median for a fixed pilot.
2. **Correct precision.** In a concentrated Wishart regime, perturbations are roughly proportional to the inverse square root of precision, and RMSEA is approximately proportional to perturbation size for small errors. To see the latter point, expand $z-\log(1+z)$ near zero. Its first nonzero term is $z^2/2$. Taking a square root of the discrepancy restores first-order scaling with the error size. If the observed median $r_{\mathrm{obs}}$ is too high, increase the excess precision $m-p+1$ by the factor $(r_{\mathrm{obs}}/r)^2$. A ratio of 1.10 raises that excess precision by about 21%. This rule is an update heuristic.
3. **Repeat with more draws.** Double the pilot size until a checked median is within 1% of target and the interval width is at most 3% of target, or the pilot limit is reached. At the limit, a final correction may be applied without a new pilot at that exact precision. Keep the history and use fresh draws to check the final calibration.

A calibration can be reused for the same model, target, and scoring convention. The exact-fit case returns $\Omega$ directly. The raw setting $m=1/r^2$ is still available through the legacy WB function. It has a different meaning from the calibrated median.

## What independent validation found

The release study used **28,000 fresh matrices** and observed no failed draws. It covered fixed scoring at 9, 15, and 30 items and targets .03, .05, and .08, plus refit scoring at 9 and 15 items and target .05. All 11 median intervals fell inside a relative band of ±2% around target. Final medians ranged from 1.45% below to 0.61% above their target. The nine-item fixed .03 case needed 8,000 draws and had a median of .029565 with interval [.029439, .029699]. Each other cell used 2,000 draws. The interval procedure allowed four planned looks within each cell using a per-cell error budget. The study evaluated those calibrations and models.

![Observed median RMSEA errors and intervals for eleven calibrations. All intervals are contained in the shaded band from minus two to plus two percent.](wb.png)

*Figure 3. Each dot shows the estimated median's relative error from target. The interval bars come from independent validation draws. The shaded band is the preset ±2% tolerance.*

# Which RMSEA and CFI pairs can occur? {#space}

**Use `fit_space()` to compute the CFI range at a fixed population RMSEA and `check_fit_pair()` to check specific values.** This is a deterministic calculation for one fixed generating model. It ranges over all positive definite correlation matrices with the requested fixed discrepancy. It also shows the projected TKL curve, which is one particular relationship inside the full feasible range. This helps put common fit thresholds in context. [Hu and Bentler (1999)](#ref-hu) studied cutoff behavior in particular simulation settings. [Marsh, Hau, and Wen (2004)](#ref-marsh) explain the limits of generalizing such cutoffs to other settings.

## Start with the projected curve

Let $B_0=-\log\det\Omega$ be the original model's discrepancy from independence, $B=-\log\det S$ be the new baseline discrepancy, and $L=\operatorname{tr}(P(S-\Omega))$. The earlier ML formula becomes $F=L-B_0+B$, since the constant $p$ cancels against $\operatorname{tr}(P\Omega)$. At a chosen RMSEA $r$, substitute $F=dr^2$ and solve for $B$:

$$
B=dr^2+B_0-L.
$$

Projected TKL makes $L=0$. Subtracting $dr^2/B$ from one leaves $B_0/B$. With $\kappa=B_0/d$, dividing numerator and denominator by $d$ gives

$$
\mathrm{CFI}=\frac{\kappa}{\kappa+r^2}.
$$

To pass a minimum CFI $c$, multiply $c\le \kappa/(\kappa+r^2)$ by its positive denominator. This gives $c\kappa+cr^2\le\kappa$. Move the first term and divide by the positive $c$. Then take a square root:

$$
r\le \sqrt{\frac{\kappa(1-c)}{c}}.
$$

For example, with $\kappa=.04$, fixed RMSEA .05 corresponds to a projected CFI of approximately .941. To reach CFI .95 along this curve, RMSEA can be at most .0459. So in that example the CFI minimum is stricter than an RMSEA limit of .05. Other error directions have other values of $L$.

<div class="calculator" id="cutoff-calculator">
<h3>Try the projected curve</h3>
<p>Change the baseline discrepancy per degree of freedom, the RMSEA limit, or the minimum CFI.</p>
<div class="calc-grid">
<label>κ <input id="kappa" type="number" min="0.000001" max="10" step="any" value="0.04"></label>
<label>RMSEA limit <input id="rmsea-limit" type="number" min="0" max="1" step="any" value="0.05"></label>
<label>Minimum CFI <input id="cfi-cutoff" type="number" min="0.000001" max="1" step="any" value="0.95"></label>
</div>
<p id="calc-result" aria-live="polite">Projected CFI 0.9412. Maximum RMSEA meeting the CFI minimum 0.0459. The CFI minimum is stricter along the projected curve.</p>
</div>

## Find the full range by optimizing the trace

At fixed $f=dr^2>0$, the numerator in $1-f/B$ stays the same. As $L$ grows, $B=f+B_0-L$ shrinks. A smaller positive denominator makes $f/B$ larger and CFI smaller. Thus **minimizing** the trace gives the **maximum** CFI, and **maximizing** the trace gives the **minimum** CFI. Because $L=\operatorname{tr}(PS)-p$, we can optimize the simpler linear objective $T=\operatorname{tr}(PS)$.

The boundary solver works with the region $F\le f$ and $\operatorname{diag}S=\mathbf 1$. The objective is linear and the region is convex. Here is why that helps.

1. Along any nonzero symmetric direction $A$, the second derivative of $-\log\det S$ is $\operatorname{tr}(S^{-1}A S^{-1}A)$. In the coordinates obtained by multiplying by $S^{-1/2}$ on both sides, it is the sum of squares of the entries of a nonzero symmetric matrix. So it is positive. Adding the linear trace term preserves strict convexity.
2. Correlations have bounded entries. A singular limit would send $-\log\det S$ to infinity while the trace stays bounded. A finite sublevel is therefore compact and admits extrema.
3. If $\Omega\ne I$, its inverse has a nonzero off-diagonal entry. Starting at an interior point with $F<f$, a sufficiently small movement of that off-diagonal pair raises or lowers the trace while staying feasible. So each extremum lies at $F=f$. Two distinct optima for the same linear objective would give an equally good interior midpoint, which strict convexity and the previous argument rule out.

These are standard convex optimization arguments applied to fixed population fit. [Boyd and Vandenberghe (2004)](#ref-convex)

## Turn the optimum condition into a computation

Let $s=+1$ when minimizing $T$, and $s=-1$ when maximizing it, so both are minimizations of $sT$. Add the discrepancy constraint with a nonnegative multiplier $\mu$ and the unit-diagonal constraints with a vector $b$. Differentiating with respect to $S$ gives the optimality equation

$$
sP+\mu(P-S^{-1})+\operatorname{Diag}(b)=0.
$$

Here $P-S^{-1}$ is the derivative of $F$ with respect to the data matrix. The diagonal multiplier has no off-diagonal entries and cannot cancel $sP$ there by itself, so $\mu>0$. Divide by $\mu$ and rearrange:

$$
S^{-1}=aP+\operatorname{Diag}(z),\qquad
a=1+s/\mu,\quad z=b/\mu.
$$

At $a=1$ the starting point is $\Omega$. The branch $a>1$ minimizes the trace for the upper CFI bound. The branch $a<1$ maximizes it for the lower bound and can continue below zero. At $a=0$, the solution is the identity.

For a fixed $a$, the off-diagonal elements of $M=S^{-1}$ are set. Choose its diagonal so $M^{-1}$ has unit diagonal. The package minimizes $\sum_i z_i-\log\det M$. Changing $z_i$ changes only the $i$th diagonal of $M$, so the gradient in that coordinate is $1-S_{ii}$. Thus a zero gradient is exactly the condition we want. Using the inverse derivative from [Cudeck–Browne](#cb), differentiating $-S_{ii}$ with respect to $z_j$ gives $S_{ij}^2$. Those squared entries form the Hessian. The solver uses a damped Newton step. The damping keeps the size of the change in precision below one in the local matrix norm, preserving positive definiteness.

Now vary $a$ to reach the desired discrepancy. The solution $S(a)$ minimizes $aT-\log\det S$ subject to unit diagonal. Comparing the minimizing inequalities at two different values of $a$ and adding them shows that larger $a$ gives smaller trace. Along the path,

$$
\frac{dF}{da}
=\operatorname{tr}\{(P-S^{-1})S'(a)\}
=(1-a)T'(a).
$$

The diagonal term dropped out because $S'(a)$ has a zero diagonal. The sign shows why discrepancy increases as you move away from one on either branch. The package brackets and solves the two scalar equations $F=f$, then converts each attained trace into CFI. It returns a warning and a missing endpoint if it cannot resolve an extremum numerically.

<details>
<summary>Why an exactly feasible solution certifies an endpoint</summary>

For a candidate $S_*$ with $F(S_*,\Omega)=f$, write $\Delta S=S-S_*$. Subtract the two discrepancy values. Add and subtract the term $\operatorname{tr}(S_*^{-1}\Delta S)$. This splits their difference into a linear part and a discrepancy measured relative to $S_*$:

$$
F(S,\Omega)-f
=\operatorname{tr}\{(P-S_*^{-1})\Delta S\}+F(S,S_*).
$$

If the precision condition holds, the trace on the right is $(1-a)\operatorname{tr}(P\Delta S)$ because the diagonal of $\Delta S$ is zero. Also $F(S,S_*)\ge0$ by the sum-of-log-terms argument. For any feasible $S$, the left side is at most zero. When $a>1$, this forces $\operatorname{tr}(P\Delta S)\ge0$, so $S_*$ minimizes the trace. When $a<1$, it forces $\operatorname{tr}(P\Delta S)\le0$, so $S_*$ maximizes the trace. Lean checked this scalar implication, given the identity and feasibility.

</details>

For three or more items, the intermediate CFI values occur too. One way to see it is to follow each unit direction of zero-diagonal perturbation out from $\Omega$. The discrepancy increases from zero to infinity along each ray, so the $F=f$ surface can be traced continuously by sweeping those directions. The space of directions stays connected even if the one pointing to $I$ is removed. CFI is continuous on that remaining surface, so it passes through all values between the endpoints or their limits. If $I$ itself lies on the surface, CFI is undefined there and the lower limit is $-\infty$. At $r=0$ and $\Omega\ne I$, the only attainable value is CFI one.

## How the bounds were checked

The study used three generating models. For each one it drew 300 symmetric zero-diagonal directions, then independently scaled each direction to five RMSEA targets using a determinant-based solve. All 4,500 generated scores fell within the computed bounds. A separate sharpness check used the eight-item equal-loading model. By symmetry and uniqueness, each endpoint must itself have a single common off-diagonal correlation. If that correlation is $z$, the all-ones vector has eigenvalue $1+(p-1)z$ and the $p-1$ directions perpendicular to it have eigenvalue $1-z$. This makes the discrepancy and CFI scalar functions of $z$. Across ten endpoint comparisons, the largest absolute difference from the main solver was $1.84\times10^{-12}$.

| Generating model at fixed RMSEA .05 | Minimum CFI | Maximum CFI | Projected CFI |
|---|---:|---:|---:|
| Eight items, equal .60 loadings | .9612 | .9801 | .9739 |
| Fifteen items, three correlated factors | .9223 | .9665 | .9537 |
| Fifty items, ten independent factors with .40 loadings | −198.5057 | .7665 | .5129 |

The large negative minimum in the weak model occurs when a feasible matrix is close to independence, making the denominator very small. In the eight-item example, an **exact** CFI of .95 at RMSEA .05 is unattainable because all matrices exceed it. A **minimum** CFI of .95 is satisfied by all of them. In the weak 50-item example even the upper endpoint falls short of .95. A numerical search over random directions samples only part of the range. The convex calculation and the independent scalar check address the endpoints.

![Fixed population CFI bounds for three generating models. The weak-loading model has a much lower upper boundary than the eight-item model.](bounds.png)

*Figure 4. The shaded region connects the five calculated pairs of endpoints. Dark dots and lines mark the projected TKL curve at those targets. The vertical marks show the range found by random search. The dotted line marks .95. Negative values are clipped from the figure.*


# Dynamic cutoffs for samples {#cutoffs}

**Use `dynamic_cutoffs()` to estimate how a fit index behaves with a particular model, sample size, and alternative.** It asks two related questions. Which cutoff would rarely reject a correctly specified model? How often would that same cutoff detect a specified kind of model error? This follows the model-specific motivation of [McNeish and Wolf (2023)](#ref-dfi). Noisemaker uses its own projected TKL alternatives and one threshold at a time. Neither engine implements the published DFI calibration procedure.

## From a covariance draw to sample indices

1. Begin with population covariance $S$. For the null, use the exact model $\Omega$. For the alternative, generate a fresh projected TKL population and check the target with a population refit. The chosen epsilon controls the concentration of the starting error.
2. Imagine drawing $N$ independent multivariate normal observations and subtracting the sample mean. The centering step removes one independent row direction. The scatter matrix, the sum of centered outer products, therefore has a Wishart law with $N-1$ degrees of freedom and scale $S$. Drawing directly from that law is equivalent for this purpose to generating the observations and retaining the scatter. Divide the scatter by $N$ for the ML covariance convention. [Wishart (1928)](#ref-wishart) · [Muirhead (1982)](#ref-muirhead)
3. Fit the analysis model to that covariance and compute $T=N F_{\mathrm{ML}}$ for the model and $T_b=N F_{\mathrm{ind}}$ for the independence baseline. In EFA the code fits the correlation version of the sample covariance. In this unrestricted scale setting the target and independence comparisons are invariant to that rescaling. CFA uses its specified covariance model with the same sample convention.
4. If $d$ is the model degrees of freedom and $d_b=\binom{p}{2}$ the baseline degrees of freedom, let $U=\max(T-d,0)$. The subtraction estimates excess discrepancy above the amount expected under exact fit in an ordinary chi-square approximation. Floor the result at zero. For CFI use $D=\max(U,T_b-d_b)$ so the denominator is at least as large as the numerator. Then the sample indices are

$$
\widehat r=\sqrt{\frac{U}{Nd}},\qquad
\widehat{\mathrm{CFI}}=1-\frac U D
\quad\text{if }D>0.
$$

When $D=0$, CFI is set to one. These formulas implement the convention used by this experiment. Other software and estimators can use different sample-size conventions or robust corrections. [Bentler (1990)](#ref-cfi) · [MacCallum, Browne, and Sugawara (1996)](#ref-power)

## Estimate false alarms and detection

For a false-alarm target $\alpha$, use the upper $1-\alpha$ quantile of null RMSEA and the lower $\alpha$ quantile of null CFI. These are different tails because high RMSEA and low CFI indicate poorer fit. For example, with $\alpha=.05$, estimate the 95th percentile for RMSEA and the 5th for CFI. Keep the thresholds fixed while simulating the alternatives. The fraction of successful alternative fits beyond a threshold estimates power for that index.

The same simulated null quantiles are reused across the epsilon conditions. Each alternative replication uses a fresh population, a fresh sample covariance, and a sample refit. The output reports quantiles, power, and counts of successful and failed replications. Power is conditional on success. The printed cutoff field is missing when power falls below the requested reporting threshold, .50 by default. The raw quantile remains available.

## Derive the faster approximation

The approximation combines a familiar idea from SEM power analysis with an additional assumption about the baseline. Under a regular local alternative, a likelihood-ratio statistic can be approximated by a noncentral chi-square. In that family, the degrees of freedom describe the central part and the noncentrality measures systematic deviation. The population discrepancy $f=dr^2$ leads to

$$
T\ \mathrel{\overset{\mathrm{approx}}{\sim}}\ \chi^2_d(Ndr^2).
$$

For projected TKL the fixed population baseline satisfies $B=F+B_0$. Multiplying by $N$ gives $NB=Ndr^2+NB_0$. The approximation uses that identity to choose the size of a baseline increment: give it the remaining degrees of freedom $d_b-d$ and noncentrality $NB_0$. Specifically, posit an independent random variable

$$
J\sim\chi^2_{d_b-d}(NB_0)
\qquad\text{and set}\qquad T_b=T+J.
$$

Independent noncentral chi-square variables add their degrees of freedom and noncentralities. Thus the constructed $T_b$ has $d_b$ degrees of freedom and noncentrality $NB$, while still sharing the modeled $T$ component. At the null take $r=0$ and keep $B_0$, since the exact factor model can still be far from independence. The approximation requires $d_b>d$. It then uses the same quantile and power calculations as the simulation engine. [MacCallum, Browne, and Sugawara (1996)](#ref-power) motivates the model-test approximation. The independent increment is a package modeling assumption.

The population identity specifies the difference in the intended noncentralities. It leaves the joint sampling law open. The factor-analysis independence submodel can be singular, and larger alternatives and parameter boundaries can alter the behavior. Epsilon changes the shape of the population error and is absent from this approximation, so it cannot predict differences by concentration.

## What the sampling study found

The study used one-factor EFA with eight indicators, equal loadings of .40 or .70, sample sizes of 200, 500, or 1,000, and alternative population RMSEA .05. At each design it ran 1,000 null calibration fits, 1,000 alternative attempts at each of three epsilon values, and 100,000 replications per null or alternative approximation. It also checked the estimated thresholds on 1,000 new normally distributed data sets per design, using raw data and a separate default-start EFA fit.

| Sample size | Simulated power across both indices, loadings, and epsilons |
|---:|---:|
| 200 | .326–.401 |
| 500 | .828–.891 |
| 1,000 | .997–1.000 |

The holdout false-alarm rates ranged from .035 to .057 with simulated cutoffs and .044 to .058 with approximate cutoffs. With 1,000 holdouts, a false-alarm rate near .05 has a conditional Monte Carlo standard error of about .007. The uncertainty in the calibration quantile adds to that. Ten of 18,000 simulated alternative attempts failed, all at loading .40. No design lost more than two attempts per epsilon condition.

At $N=200$ with .40 loadings, the simulated CFI threshold was .873 and the approximate threshold was .886, the largest absolute CFI threshold difference in the study. In that design the simulated CFI power ranged from .326 to .355 across epsilon, while the approximation gave .380. The example shows where a quick approximation can be useful for planning and where direct simulation offers additional information. The study concerns continuous normal one-factor EFA and the specified alternatives.

![Panels for CFI and RMSEA at loadings .40 and .70. Power rises across the sample sizes for both engines, and the approximation has a dashed line.](power.png)

*Figure 5. Each color and symbol marks an epsilon value or the approximation. The dotted horizontal line is the reporting threshold for power. The same fitted sample supplies both indices.*

# Run a small study in R {#workflow}

The batch API separates the model, method, and target. Use `fit_indices()` to inspect the outcome for each requested draw. A successful draw can be accessed with `x[[i]]`, while `as.array(x)` gives the complete array. With `on_error = "keep"`, the result preserves each requested draw's index, puts missing values in a failed matrix slice, and records the reason. Configuration and calibration errors still stop the call.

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

# Evaluate the same successful population after refitting.
first <- which(scores$converged)[1]
evaluate_fit(model, draws[[first]], fit = "refit")

# Locate the target in fixed population fit space.
space <- fit_space(model, rmsea = c(.03, .05, .08), cfi = .95)
check_fit_pair(model, rmsea = .05, cfi = .95)
plot(space, draws = draws)
```

You can swap in `method_tkl()` to target CFI directly, `method_cb()` to generate a projected matrix perturbation, or `method_wb()` to use the calibrated median. To target a *refitted* score during generation, set `fit = "refit"` in `add_model_error()`. Calling `evaluate_fit()` afterwards just measures the existing draw.

For a CFA, use named item correlations and syntax describing the analysis model. In the following example every item correlation is .36, and the first two loadings are constrained equal.

```r
population <- .64 * diag(6) + .36
dimnames(population) <- list(letters[1:6], letters[1:6])
cfa <- cfa_model("F =~ l*a + l*b + c + d + e + f", population)

set.seed(42)
cfa_draws <- add_model_error(
  cfa, method_projected_tkl(), rmsea = .04, n = 3, fit = "refit"
)
fit_indices(cfa_draws)

# A quick planning calculation. Use engine = "simulate" for a full check.
set.seed(42)
dynamic_cutoffs(model, n = 500, rmsea = .05, engine = "approx", reps = 2000)
```

For large runs, `walk_model_error()` passes an indexed chunk to a callback. A double-precision $p\times p$ matrix needs about $8p^2$ bytes of numeric storage, so $b$ retained matrices take about $8p^2b$ bytes before object overhead. For 120 items that is about 1.15 GB for 10,000 draws, or 11.52 MB for one chunk of 100. Summarize or save each chunk inside the callback. The function reuses a prepared projection or WB calibration as appropriate and preserves the global draw indices. Callbacks that consume random numbers change the sequence of subsequent draws.

```r
set.seed(42)
walk_model_error(
  model, method_cb(), rmsea = .05, n = 1000, chunk_size = 100,
  on_error = "keep",
  callback = function(chunk) {
    rows <- fit_indices(chunk)
    message("Through draw ", max(rows$.draw), ": ",
            sum(rows$converged), " successful in this chunk")
  }
)
```

# Evidence and reproduction {#reproduce}

The numerical summaries refer to two stages of development. The rebuild's release grid and WB calibration runs cover the updated TKL, CB, fit conventions, and batches. The later three-study report covers projected TKL, constrained CFA, fit-space bounds, and dynamic cutoffs. The study tables were reproduced by rendering the combined R Markdown report with `rerun = TRUE`. All nine displayed tables matched the archived report. The charts here use the archived study data and the release WB summary.

| Evidence | Repository source or artifact |
|---|---|
| Paired fixed and refitted scores | `tools/fit-comparison.md` and `tools/compare-fit.R` |
| TKL search and constraint comparison | `tools/phase3-validation.md` and `tools/compare-tkl.R` |
| TKL and CB release grid, WB intervals, and timing | `tools/phase5-validation.md`, `tools/release-grid.R`, `tools/release-wb.R`, and `tools/profile-workloads.py` |
| Projected TKL, fit-space, and cutoff designs and archived results | `studies/noisemaker-validation.Rmd` and the corresponding `projection.rds`, `boundaries.rds`, and `cutoffs.rds` |
| Formal checks of the scalar population math | @LEAN_PROOF_DOWNLOAD@ |

Lean checked the real-valued scale equation after spectral reduction, the CFI curve and cutoff algebra, and the sufficiency of the scalar endpoint certificate. The formal results assume the stated trace and discrepancy identities. The study reruns exercise the floating-point implementation, fit optimizers, and simulation. The observed failure rates and cutoffs carry uncertainty from the models, random draws, and fitting methods used.

To reproduce the three studies, install the development package that contains the projected TKL, fit-space, and cutoff functions. From the repository's `studies` directory, run the command below in R with the dependencies and Pandoc installed. With the default render parameters, the report instead reads the archived results when those files are available.

```r
rmarkdown::render("noisemaker-validation.Rmd", params = list(rerun = TRUE))
```

# References {#references}

- [Bentler (1990)]{#ref-cfi}. Comparative fit indexes in structural models. *Psychological Bulletin, 107*(2), 238–246. [Journal DOI](https://doi.org/10.1037/0033-2909.107.2.238).
- [Boyd and Vandenberghe (2004)]{#ref-convex}. *Convex Optimization*. Cambridge University Press. [Author-hosted book](https://stanford.edu/~boyd/cvxbook/).
- [Browne and Cudeck (1992)]{#ref-rmsea}. Alternative ways of assessing model fit. *Sociological Methods & Research, 21*(2), 230–258. [Journal article](https://doi.org/10.1177/0049124192021002005).
- [Cudeck and Browne (1992)]{#ref-cb}. Constructing a covariance matrix that yields a specified minimizer and a specified minimum discrepancy function value. *Psychometrika, 57*(3), 357–369. [Journal article](https://doi.org/10.1007/BF02295424).
- [Hu and Bentler (1999)]{#ref-hu}. Cutoff criteria for fit indexes in covariance structure analysis. *Structural Equation Modeling, 6*(1), 1–55. [Journal article](https://doi.org/10.1080/10705519909540118).
- [Jöreskog (1969)]{#ref-joreskog}. A general approach to confirmatory maximum likelihood factor analysis. *Psychometrika, 34*(2), 183–202. [Journal article](https://doi.org/10.1007/BF02289343).
- [MacCallum, Browne, and Sugawara (1996)]{#ref-power}. Power analysis and determination of sample size for covariance structure modeling. *Psychological Methods, 1*(2), 130–149. [Article PDF](https://www.statpower.net/Content/312/Handout/MacCallumBrowneSugawara96.pdf).
- [Marsh, Hau, and Wen (2004)]{#ref-marsh}. In search of golden rules. *Structural Equation Modeling, 11*(3), 320–341. [University publication record](https://research.cuhk.edu.hk/en/publications/in-search-of-golden-rules-comment-on-hypothesis-testing-approaches-2/).
- [McNeish and Wolf (2023)]{#ref-dfi}. Dynamic fit index cutoffs for confirmatory factor analysis models. *Psychological Methods, 28*(1), 61–88. [Journal article](https://doi.org/10.1037/met0000425).
- [Muirhead (1982)]{#ref-muirhead}. *Aspects of Multivariate Statistical Theory*. Wiley. [Publisher's book page](https://doi.org/10.1002/9780470316559).
- [Petersen and Pedersen (2012)]{#ref-matrix}. *The Matrix Cookbook*. [Reference PDF](https://course.ccs.neu.edu/cs6220f17/ssl/maths/petersen-pederson-matrix-cookbook.pdf).
- [R Core Team, factor analysis documentation]{#ref-factanal}. Maximum-likelihood factor analysis with `stats::factanal()`. [R manual](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/factanal.html).
- [Rosseel (2012)]{#ref-lavaan}. lavaan: An R package for structural equation modeling. *Journal of Statistical Software, 48*(2), 1–36. [Journal article](https://www.jstatsoft.org/article/view/v048i02).
- [Steiger (1990)]{#ref-steiger}. Structural model evaluation and modification. *Multivariate Behavioral Research, 25*(2), 173–180. [Journal article](https://doi.org/10.1207/s15327906mbr2502_4).
- [Tucker, Koopman, and Linn (1969)]{#ref-tkl}. Evaluation of factor analytic research procedures by means of simulated correlation matrices. *Psychometrika, 34*(4), 421–459. [Journal article](https://doi.org/10.1007/BF02290601).
- [Wishart (1928)]{#ref-wishart}. The generalised product moment distribution in samples from a normal multivariate population. *Biometrika, 20A*(1–2), 32–52. [Journal article](https://doi.org/10.1093/biomet/20A.1-2.32).
- [Wu and Browne (2015)]{#ref-wb}. Quantifying adventitious error in a covariance structure as a random effect. *Psychometrika, 80*(3), 571–600. [Open article](https://pmc.ncbi.nlm.nih.gov/articles/PMC5439333/).
