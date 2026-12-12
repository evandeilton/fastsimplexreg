# Changelog

## fastsimplexreg (development version)

### Breaking changes

- [`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md):
  formula part 3 always models `P(Y = 0)` and part 4 always models
  `P(Y = 1)`. For data with ones only, write `y ~ x | z | 1 | w`.
- [`residuals()`](https://rdrr.io/r/stats/residuals.html) for
  zero/one-inflated fits defaults to `"quantile"` and gains a `seed`
  argument.
- [`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
  drops the argument `hessian_rel_step`, which had no effect. It stays
  in
  [`fastsimplexreg.control()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.control.md)
  for mixed models.
- `fastsimplexgee(corr = "AR1")` takes lags from `time`, which must be
  integer-valued. Tied times within a cluster are an error for `"AR1"`
  and `"CAR1"`.
- More than 200 quadrature points (`nAGQ` or `nGH`) is an error.
- An aliased random-effects design in
  [`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)
  is an error that names the columns.

### New features

- `fastsimplexregmixed(type = "REML")` estimates the dispersion
  coefficients and variance components from the marginal likelihood with
  the mean coefficients integrated out by the Laplace approximation.
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`anova()`](https://rdrr.io/r/stats/anova.html) and
  [`confint()`](https://rdrr.io/r/stats/confint.html) support these
  fits; `reml_laplace_rise` reports the accuracy of the Laplace step.
- [`predict()`](https://rdrr.io/r/stats/predict.html) for
  zero/one-inflated fits gains `se.fit` (delta method).

### Estimates that change

- REML for fixed-effects and zero/one-inflated fits uses the observed
  information of the mean coefficients, as in Cox and Reid (1987). The
  expected information left most of the dispersion bias uncorrected when
  the dispersion is large. With constant dispersion the estimate is
  `sum(w * d) / (sum(w) - p)`, with `d` the unit deviances.
- [`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)
  uses the exact gradient of the adaptive Gauss-Hermite log-likelihood,
  so every `nAGQ` returns the maximizer of the reported value.
  `nAGQ = 1` gives the Laplace estimate; it used to give the joint mode
  of the fixed and random effects. Differences are negligible for
  `nAGQ >= 11`.
- Gauss-Hermite weights are accurate for up to 200 points. They lost
  accuracy from about 60 points, which gave wrong mixed-model
  log-likelihoods.
- Mixed fits no longer stop at a zero variance component when the
  log-likelihood rises from zero variance, or when a better positive
  value is found.
- Mixed models integrate over standardized random effects, so the
  likelihood is accurate at zero variances and correlations of one. With
  two or more random effects and few quadrature points the
  log-likelihood can change slightly.
- When the conditional density of a cluster has several modes, the mixed
  model uses the highest one found and reports the count in
  `n_multimodal`.
- [`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md)
  estimates a constant dispersion by `sum(d) / (N - p)`, and `alpha`
  from equation (5) of Song, Qiu and Tan (2004) for every structure,
  using all within-cluster pairs. The largest changes are for `"AR1"`,
  which used lag-1 pairs only. `alpha` does not depend on the scale of
  the weights, and `"CAR1"` fits do not depend on the unit of `time`
  (`log_alpha` gives the decay parameter).
- Observations with zero weight no longer count in
  [`nobs()`](https://rdrr.io/r/stats/nobs.html),
  [`df.residual()`](https://rdrr.io/r/stats/df.residual.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html).
- Pearson, deviance and standardized residuals include the square root
  of the prior weights, which also corrects
  [`cooks.distance()`](https://rdrr.io/r/stats/influence.measures.html)
  for weighted fits. The pseudo R-squared and the lag diagnostic of GEE
  fits are weighted.

### Convergence and diagnostics

- `convergence = 0` is reported only at a stationary point. All
  likelihood fits test the Newton decrement when the Hessian is positive
  definite, and the gradient otherwise. The decrement does not depend on
  the units of the covariates and is proportional to the weights.
  Messages quote the gradient of the returned estimate.
  [`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md)
  requires that the estimating equations are solved.
- [`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md)
  starts from the independence maximum likelihood fit, which avoids
  convergence failures with the `cloglog` and `neglog` links.
- Covariates are scaled internally and results reported in the original
  units. Estimates no longer depend on the units; a dispersion covariate
  with very small values could give wrong estimates with
  `convergence = 0`.
- Fixed-effects REML fits try up to three starting points and report
  `convergence = 2` when none reaches a stationary point. With at most
  200 observations and no `start`, the first two are always compared and
  the larger restricted log-likelihood is kept. REML is an error when
  `sum(w) <= p`.
- Mixed fits try more starting values when the first run fails or, in
  small samples, when responses are close to 0 or 1. At a singular
  covariance matrix the standard errors of the other parameters are
  reported, with a warning.
- [`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md)
  detects a singular sensitivity matrix from its condition number,
  whatever the units of the covariates.
- Coefficients that cannot be estimated from the observations with
  positive weight are `NA`, as in
  [`glm()`](https://rdrr.io/r/stats/glm.html).
- New warnings: dispersion collapsing to zero, separated boundary
  submodels, clusters with several modes or without one, a GEE `alpha`
  on the boundary of its range, numerical fallbacks in the GEE, and
  information criteria of REML fits.
- [`anova()`](https://rdrr.io/r/stats/anova.html) compares REML fits
  only with REML fits that share the mean design, response, weights,
  offset and link, and stops for zero/one-inflated REML fits.
- Profile confidence intervals name the bound that could not be
  computed, and handle variance components that reach zero on the
  profile path.
- The calibration panel of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for
  zero/one-inflated fits is a binned reliability plot with 95% Wilson
  intervals, and the correlation panel for GEE fits uses time lags.
- Quantile residuals of zero/one-inflated fits are accurate in both
  tails; they were limited to about 7.9 in absolute value.
- [`simulate()`](https://rdrr.io/r/stats/simulate.html) keeps rows
  dropped by `na.exclude` as `NA`.

## fastsimplexreg 0.3.1

### New features

- **Diagnostic plots for zero/one-inflated models
  ([`plot.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_zois.md)).**
  Added an S3 [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  method for `simplex_zois` fits from
  [`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md)
  matching the `ggplot2` / `patchwork` diagnostic style of
  [`plot.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_fast.md),
  [`plot.simplex_fast_mixed()`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_fast_mixed.md),
  and
  [`plot.simplex_gee()`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_gee.md).
  Supports up to five panels: residuals vs. overall fitted mean, Normal
  Q-Q of randomized quantile residuals, scale-location, observed
  vs. fitted values, and boundary probability calibration for the active
  `y = 0` and/or `y = 1` components, with reproducible `seed` control
  and `"quantile"` or `"response"` residual types.

## fastsimplexreg 0.3.0

### New models

- **Longitudinal simplex GEE
  ([`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md)).**
  Score-based generalized estimating equations in C++ with OpenMP for
  repeated-measures proportions, supporting `"Ind"`, `"Exc"`, `"AR1"`
  and continuous-time `"CAR1"` working correlations, Liang-Zeger robust
  and model-based covariance matrices, QIC / QICu, residual
  autocorrelation plots, and standard extractor and `broom`/`generics`
  methods.
- **Zero/one-inflated simplex regression
  ([`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md)).**
  Handles continuous proportions on the closed interval `[0, 1]` with
  point mass at 0, at 1, or at both through a multi-part `Formula`
  (`y ~ mu | phi | zero | one`), exact factorized maximum likelihood,
  randomized quantile residuals, simulation, and standard extractor
  methods.

### Extensions to fixed and mixed models

- **Cox-Reid REML (`type = "REML"`).**
  [`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
  and
  [`fastsimplexreg.fit()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
  support Cox-Reid restricted maximum likelihood for bias-adjusted
  dispersion estimates in small samples.
- **Additional links and observation weights.** Added the `"cauchit"`
  mean link and `"loglog"` alias (matching `"neglog"`), `"sqrt"` and
  `"identity"` dispersion links (`link.phi`), and case `weights` (plus
  [`weights()`](https://rdrr.io/r/stats/weights.html) extractors) across
  fixed, mixed, GEE, and zero/one-inflated models.
- **Mixed-model inference and prediction.** Added population-marginal
  predictions `predict(fit, type = "marginal")` via 1D Gauss-Hermite
  projection, AGHQ posterior means and covariances in
  `ranef(fit, method = "mean")`, unconditional cluster simulation in
  `simulate(fit, re.form = NA)`, and profile-likelihood confidence
  intervals `confint(fit, method = "profile")` for both fixed and mixed
  fits.
- **New functions and S3 methods.** Exported
  [`fastsimplexreg.fit()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
  [`fastsimplexreg.control()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.control.md),
  [`simplex_linkfun()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_linkinv.md),
  and [`fixef()`](https://rdrr.io/pkg/nlme/man/fixed.effects.html).
  Added [`anova()`](https://rdrr.io/r/stats/anova.html) (with Self-Liang
  boundary-adjusted likelihood-ratio tests for variance components),
  [`extractAIC()`](https://rdrr.io/r/stats/extractAIC.html),
  [`hatvalues()`](https://rdrr.io/r/stats/influence.measures.html),
  [`cooks.distance()`](https://rdrr.io/r/stats/influence.measures.html),
  `pseudo.r.squared`,
  [`formula()`](https://rdrr.io/r/stats/formula.html),
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html), and
  [`update()`](https://rdrr.io/r/stats/update.html) for mixed fits,
  `vcov(..., model = ...)` submodel slicing, delayed S3 methods for
  [`sandwich::estfun()`](https://zeileis.codeberg.page/sandwich/reference/estfun.html),
  [`sandwich::bread()`](https://zeileis.codeberg.page/sandwich/reference/bread.html),
  and `generics`/`broom` (`tidy()`, `glance()`, `augment()`), and
  `stdPerr` (exact-variance Pearson), `stdscor` (standardized score),
  and `adjvar` residual types.
- Mixed fits also gain
  [`deviance()`](https://rdrr.io/r/stats/deviance.html),
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html),
  [`terms()`](https://rdrr.io/r/stats/terms.html), and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html).
  `coef(fit, "all")` prefixes dispersion terms with `(phi)_`, and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) defaults to
  `model = "fixed"` so it conforms to
  [`coef()`](https://rdrr.io/r/stats/coef.html) (pass `model = "all"`
  for the full covariance matrix including variance components).

### Performance

- **Analytic observed Hessian and hybrid Fisher-scoring/Newton solver.**
  Fixed-effects fits compute the observed information analytically in a
  single C++ OpenMP pass rather than by finite differences, and use a
  hybrid Fisher-scoring to damped Newton-Raphson solver for moderate
  dimensions (`d <= 32`) with scaled-`H0`, `O(d^2)` BFGS for wider
  designs.
- **Zero-allocation mixed engine.** For `q <= 3` random effects, the
  AGHQ cluster loop runs in stack arithmetic with per-thread scratch
  buffers and no BLAS/LAPACK calls inside OpenMP, removing thread
  contention and speeding up large mixed fits substantially.
- **C++ OpenMP across post-fit methods.** Residuals, deviance, expected
  Fisher information, starting values, and fixed/mixed predictions all
  run in C++ with OpenMP;
  [`dsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)/[`psimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)/[`qsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)/[`rsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  avoid unnecessary copies on named doubles and use scalar fast paths;
  `.simplex_aliased()` uses a fast Cholesky rank check before falling
  back to QR.
- **Compensated summation.** The objective and score use
  block-compensated accumulation (TwoSum) so large single-thread fits do
  not stall near the optimum and match multi-thread runs to rounding.

### Fixes

- **OpenMP thread safety.** Replaced R C API calls (`R::pnorm`, `ISNAN`,
  `R_FINITE`) inside OpenMP regions with pure C++ math primitives, added
  `-DARMA_NO_DEBUG`, and added periodic interrupt checks in
  [`rsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md).
- **Exact
  [`rsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  at extreme dispersion.** Removed catastrophic cancellation in the
  inverse-Gaussian draw so extreme `phi` values no longer collapse to
  tiny values or touch the boundary of `(0, 1)`.
- **Exact tails in
  [`psimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md),
  [`qsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md),
  and quantile residuals.** Both tails of
  [`psimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  and
  [`qsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  are evaluated accurately down to tiny `mu` and `p` (including
  `log.p = TRUE` near 0 and 1), and upper-tail quantile residuals switch
  to the upper tail rather than overflowing to `Inf`.
- **Formula prediction and scoping.** Preserved `predvars` and
  `dataClasses` across submodels and routed `predict(newdata)` through
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html), so
  [`poly()`](https://rdrr.io/r/stats/poly.html),
  [`scale()`](https://rdrr.io/r/base/scale.html), splines, constants
  (such as `sin(pi * x)`), and external offsets predict accurately.
  [`predict()`](https://rdrr.io/r/stats/predict.html) also evaluates
  only the covariates needed by the requested `type` and `re.form`, and
  [`predict.simplex_fast_mixed()`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_fast_mixed.md)
  honors `na.action = na.exclude` and preserves row names.
- **Aliased designs, `subset`, and diagnostics.** Fixed
  [`vcov()`](https://rdrr.io/r/stats/vcov.html)/`hessian` row names on
  aliased fixed-effects fits; extended rank-deficiency detection to
  mixed fits; excluded aliased parameters from
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html), and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html); forwarded `subset` and
  `weights` through
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html); made
  starting values offset-aware; rejected non-finite gradients;
  distinguished non-convergence from `inference = FALSE` in summaries;
  and fixed
  [`ngrps()`](https://evandeilton.github.io/fastsimplexreg/reference/ngrps.md)
  coexistence with `lme4`.

### Documentation and packaging

- Moved `ggplot2` from `Imports` to `Suggests` and dropped `rlang` to
  keep the base installation lightweight.
- Standardized spelling to en-US (`Language: en-US`).

## fastsimplexreg 0.2.4

Correctness fixes to 0.2.3.

### Silently wrong results (fixed)

- **[`confint()`](https://rdrr.io/r/stats/confint.html) on a mixed fit
  reported another parameter’s interval.** There was no
  `confint.simplex_fast_mixed`, so dispatch fell through to
  [`stats::confint.default`](https://rdrr.io/r/stats/confint.html),
  which indexes [`vcov()`](https://rdrr.io/r/stats/vcov.html) by *name*
  – and [`coef()`](https://rdrr.io/r/stats/coef.html) of a mixed fit
  repeated `"(Intercept)"` across the mean and dispersion submodels.
  Both rows resolved to the first match: the dispersion intercept was
  reported with the mean intercept’s interval, one that need not even
  contain its own estimate, while the variance components vanished from
  the table. There is now a method, selecting by position over the full
  parameter vector.
- **[`offset()`](https://rdrr.io/r/stats/offset.html) in the formula was
  silently dropped.** The `terms` object recorded it, the design matrix
  omitted it, and nothing warned, so the fitted model was not the model
  the user wrote. Offsets are now honored in both fitters, kept separate
  per submodel, and rebuilt from `newdata` in
  [`predict()`](https://rdrr.io/r/stats/predict.html).
- **`subset` was an index vector, not an expression.** The documentation
  reproduced `glm`’s wording. `subset = x1 > 0` errored loudly when no
  `x1` existed in the caller, but silently used *that* vector when one
  did – fitting the wrong rows with no symptom. It is now evaluated
  inside `data` first, as in
  [`stats::lm()`](https://rdrr.io/r/stats/lm.html). Every previously
  working call form still works.
- **Adaptive quadrature discarded the mass that mattered.** The AGHQ
  node pruning tested the product Gauss-Hermite weight, but the adaptive
  transform undoes the `e^{-t^2}` factor, so a node’s real multiplier is
  `logW + t2`. Pruning discarded 5.7% of the effective quadrature mass
  at `nAGQ = 11` and 48.7% at `nAGQ = 21`, which made the AGHQ sequence
  *stop converging*: raising `nAGQ` moved the marginal log-likelihood
  away from its limit. Pruning is removed.
- **Rank-deficient designs returned an arbitrary split.** With
  `x2 = 2 * x1` the fit reported `x1 = 0.105` and `x2 = 0.210`, two
  numbers that mean nothing individually. Aliased columns are now
  detected before fitting by the same pivoted QR
  [`lm()`](https://rdrr.io/r/stats/lm.html) uses, and reported as `NA`.
- **[`deviance()`](https://rdrr.io/r/stats/deviance.html) was
  identically `nobs`.** The score equation for the dispersion submodel
  forces `sum(dev_i/phi_i) = n` whenever it has an intercept, so the
  reported “Deviance” was the same number for every model. The default
  is now the unscaled deviance; `type = "scaled"` still gives the old
  quantity, documented.

### Statistical accuracy

- **Exact Fisher information.**
  `I(mu) = 1/(phi mu^3 (1-mu)^3) + 3/(mu(1-mu))`; the second term was
  missing, understating the information by up to 4.75x. New
  `information = c("observed", "expected")` argument on
  [`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
  offers the closed-form expected information, which is exactly block
  diagonal in `(beta, gamma)` and positive definite by construction. The
  default stays `"observed"`, following Efron and Hinkley (1978).
- **[`psimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  is a closed form.** The adaptive Gauss-Legendre quadrature is replaced
  by an exact expression, agreeing with seeded numerical integration to
  1.8e-13. `log.p` is now computed on the log scale throughout:
  `psimplex(0.15, 0.5, 0.01, log.p = TRUE)` returned `-Inf` where the
  true value is `-773.216`.
- **Quantile residuals (Dunn and Smyth, 1996) are now the default.**
  Under a correct model, Pearson residuals rejected up to 100% of fits
  in a Shapiro-Wilk check – and Pearson was what
  [`summary()`](https://rdrr.io/r/base/summary.html) printed as its
  residual summary. Quantile residuals hold their nominal rate.
- **The AGHQ scaling matrix is ridged, not switched.** Replacing the
  observed curvature outright by the Fisher information made the
  objective discontinuous in `theta`, by 0.04 to 2.0 nats.

### Contracts and guards

- `na.action = na.exclude` now pads
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html) back to
  `nrow(data)`, as `glm` does; it was accepted and ignored.
- Dispersion coefficients are named `(phi)_*` in the full parameter
  vector, as in **betareg**, so
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`confint()`](https://rdrr.io/r/stats/confint.html) can be indexed by
  name unambiguously. The per-submodel tables in
  [`summary()`](https://rdrr.io/r/base/summary.html) keep bare names.
- The packed `omega` diagonal is labeled `logchol.*` for `q >= 2`: it is
  the *conditional* standard deviation there, not the marginal one, and
  reading it as an SD understated a random slope by a factor of 1.95.
- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html) carry the
  observation labels.
- `nAGQ < 5` warns; `inner_maxit < 10` is refused; a single-level
  grouping factor is refused and an all-singleton design warns.
- [`ngrps()`](https://evandeilton.github.io/fastsimplexreg/reference/ngrps.md)
  no longer breaks when **lme4** is attached afterwards.
- [`summary()`](https://rdrr.io/r/base/summary.html) now reports the
  diagnostics the fit object already stored: vcov rank, pseudo-inverse
  use, ill-conditioning, saturated observations, aliased coefficients,
  and whether inference was computed at all.

### Parallelism and the C++ backend

- **The linear predictors are no longer computed through BLAS.**
  `X %*% beta` and `Z %*% gamma` were two `gemv` calls, serial with
  respect to the package’s own OpenMP region, and a threaded BLAS made
  them *slower*: a 1e6 x 2 matvec took 14.9 ms across 24 OpenBLAS
  threads against 5.4 ms pinned to one. They were also an Amdahl ceiling
  – 24% of an evaluation on one thread but 71% on sixteen. `eta` is now
  accumulated inside the existing parallel loop, in the same column
  order a column-major `gemv` uses, and the single-threaded result is
  **bit-identical** to the BLAS version across every `p` and link
  tested. End-to-end speed-ups on a 24-core machine:

  | problem         | 2 threads | 4    | 8    | 16   |
  |-----------------|-----------|------|------|------|
  | n = 1e5, p = 5  | 1.4x      | 2.2x | 2.1x | 2.2x |
  | n = 1e6, p = 10 | 1.9x      | 3.2x | 5.0x | 5.2x |
  | n = 5e6, p = 10 | 1.1x      | 3.3x | 5.1x | 5.1x |

  The same n = 1e5 case was previously a *loss* at every thread count
  under default BLAS settings (0.22x at 16 threads).

- **Long calls can be interrupted.** There was no interrupt check
  anywhere in the C++ backend, so `Ctrl-C` was dead for the whole of a
  `.Call` – measured at 154 s for a single-threaded fit at n = 2e6.
  `Rcpp::checkUserInterrupt()` (which throws, so destructors unwind,
  rather than `R_CheckUserInterrupt()` which longjmps) now runs at the
  top of each BFGS iteration, at the top of each finite-difference
  Hessian column, and between 65536-element chunks of the `d`/`p`/`q`
  loops.

- **Exceptions can no longer escape a parallel region.** A throw
  crossing an OpenMP structured block terminates the process rather than
  unwinding (verified: SIGABRT, the outer `catch` never runs). One
  `arma::inv()` call in the cluster loop used the throwing overload; it
  now uses the boolean form like every other decomposition there. The
  cluster loop body, which performs about twenty Armadillo allocations
  per cluster, is wrapped so that a `std::bad_alloc` under memory
  pressure becomes a clean R error instead of an abort.

- **A badly scaled design converges.** The first BFGS trial step was 1.0
  in the units of the raw gradient. With a covariate scaled by 1e5 that
  overshoots by eight orders of magnitude and the 40 available halvings
  never reach a decrease, so the fit stopped at iteration 1 with a
  log-likelihood 155.5 units below what
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) reaches on the
  identical objective. The step is now scaled while `H` is still the
  identity – which is also 22% *cheaper* on ordinary fits.

- **`RhpcBLASctl` (Suggests) is used to pin the BLAS** for the duration
  of a mixed fit and restore it afterwards, worth a further 34% at four
  threads.

- Parallel behavior is now tested (`tests/testthat/test-parallel.R`):
  the distribution functions are bit-identical across thread counts,
  fits agree to floating-point noise, and interruptibility has a
  regression test.

- Removed the adaptive Gauss-Legendre quadrature, dead since the CDF
  became a closed form.

### Packaging

- `Depends: R (>= 4.0.0)` – no R 4.1 feature is used.
- Suggests now declares what is actually used: `microbenchmark` (the
  shipped benchmark script) and `MASS` (a mixed-model test).
  `simplexreg` is deliberately NOT declared – it is archived on CRAN, so
  declaring it would produce a permanent NOTE;
  `inst/benchmark/run_benchmark.R` guards it with
  [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html) and says
  so in its header.
- Added `inst/CITATION`; fixed the test-coverage workflow (dropped the
  archived `simplexreg` reference); dropped the redundant
  `SystemRequirements: C++17`; fixed a 404 badge in the README.

## fastsimplexreg 0.2.3

Correctness release. All estimates, log-likelihoods, deviances, fitted
values, residuals, densities and random draws are numerically unchanged
from 0.2.2; what changed is what the package does when something is
*wrong*.

### Breaking changes

- **The distribution functions now recycle instead of erroring.**
  [`dsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  and
  [`rsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  used to require `mu`/`phi` of length 1 or `length(x)`; they now
  recycle all arguments to their common maximum length, which is the
  base-R convention (`dnorm(1:3, mean = 1:2)`).
- **`NA` and invalid parameters no longer collapse to `0`.**
  [`dsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  returned `0` (`-Inf` on the log scale) for `NA` input and for an
  out-of-domain `mu`/`phi`, turning “missing” into “impossible”. `NA`
  now propagates as `NA`, `NaN` as `NaN`, and an out-of-domain parameter
  gives `NaN` with the canonical “NaNs produced” warning.
  [`rsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  gives `NaN` with “NAs produced” instead of aborting the call.

### Inference (critical)

- **Standard errors are never reported as a confident zero again.** With
  collinear or otherwise unidentified covariates the Hessian could be
  singular or indefinite, [`solve()`](https://rdrr.io/r/base/solve.html)
  would still succeed, and `sqrt(pmax(diag(vcov), 0))` turned the
  resulting negative variances into `SE = 0` – so
  [`summary()`](https://rdrr.io/r/base/summary.html) printed `z = Inf`
  and `p = 0` for a parameter the data cannot identify, with no warning.
  Inversion now goes through an eigen-decomposition of the equilibrated
  (correlation-scale) information matrix: only the strictly positive
  spectrum is inverted (a Moore-Penrose pseudo-inverse), directions of
  negative curvature are refused rather than turned into variances,
  every parameter loading on a discarded direction gets `SE = NA`, and
  the affected parameters are named in a warning. A merely
  ill-conditioned but full-rank fit keeps its (large, honest) standard
  errors and gets a separate warning.
- New components on the fitted object: `vcov_rank`, `vcov_pseudo`,
  `vcov_condition`, `vcov_eigenvalues` and `n_saturated`.
- **Saturation of the mean link is reported.** The likelihood path
  floors the mean at `1e-12`, which zeroes those observations’
  contribution to the score. That now raises a warning naming how many
  observations are affected.

### New

- [`psimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  and
  [`qsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  complete the `d`/`p`/`q`/`r` family, with `lower.tail` and `log.p`.
  The CDF uses adaptive Gauss-Legendre quadrature with panels seeded
  around the mean (so a sharply peaked density is always resolved) and
  agrees with
  [`stats::integrate()`](https://rdrr.io/r/stats/integrate.html) to
  ~1e-15;
  [`qsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  inverts it by safeguarded Newton-bisection.

### Prediction

- [`predict()`](https://rdrr.io/r/stats/predict.html) now preserves the
  length of `newdata`: rows dropped for missingness come back as `NA`
  instead of silently yielding a shorter, unaligned vector. All model
  parts are built from the same set of complete rows, so they can no
  longer end up with different row counts.
- [`predict()`](https://rdrr.io/r/stats/predict.html) on a mixed fit
  **errors** when `newdata` lacks the grouping column. It previously
  returned population-level predictions under the label of conditional
  ones, silently. Rows whose group level was not seen in the fit still
  fall back to a zero random effect, but that substitution is now
  announced.
- Population-level prediction on a mixed fit stored with `model = FALSE`
  errors instead of resolving covariates in the caller’s environment,
  where it could return predictions of the wrong length built from
  unrelated objects.
- A variable required by the model but absent from `newdata` is an
  error.

### Numerical / C++

- The reporting path
  ([`simplex_linkinv()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_linkinv.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html)) no longer
  applies the likelihood path’s `1e-12` floor. It is clamped only at the
  representable boundary, so fitted means keep their full dynamic range
  (`simplex_linkinv(-40, "logit")` is `4.2e-18`, not `1e-12`) while
  remaining strictly inside the open support `(0, 1)` that the density
  and the residual formulas require.
- `simplex_mixed_ranef_cpp()` no longer reads uninitialized memory: the
  Fisher fallback for the posterior covariance consumed a buffer that
  the observed loop could leave partially filled, and the return value
  of the link map was discarded.
- The mixed model’s inner mode solver no longer commits a step its line
  search rejected, and no longer compares against the objective at an
  inadmissible point. A warm-started mode inherited from an outer trial
  point that was later rejected is now discarded when the cold start
  beats it, removing a path dependence in the objective.
- [`VarCorr()`](https://rdrr.io/pkg/nlme/man/VarCorr.html)’s `sigma`
  argument is inert for a simplex mixed model; supplying anything other
  than `1` now warns instead of being silently ignored.

### Mixed-model convergence

- **Roughly a quarter of mixed fits were reported as optimizer failures
  when they had in fact converged**, and because standard errors are
  only computed at a converged fit, those perfectly good fits silently
  lost their inference. Measured over a grid of 240
  `(J, nj, nAGQ, seed)` combinations, 26.2% ended with code 2;
  restarting the optimizer from the reported stopping point gained a
  median of 1.6e-11 in log-likelihood – it was an optimum, not a
  failure. The failure rate is now 0% over the same grid.

  The rate depends on `nAGQ`, not on the number of groups: 55% at
  `nAGQ = 3`, 47% at 5, 3% at 7 and 0% at the default 11, while being
  flat in `J` (25-29%) and in cluster size. The cause is that the
  analytic score is the exact score of the *true* marginal likelihood
  (Fisher’s identity), not of its `nAGQ`-point quadrature approximation,
  so `grad_tol` is unreachable when `nAGQ` is small and the run ends on
  a line-search failure instead.

  Two changes: when a line search fails, the inverse-Hessian
  approximation is reset and the iteration is retried once from a clean
  steepest-descent direction (it goes stale, and this recovers real
  progress – it moved 59 of 180 stopping points, every one of them to a
  *higher* log-likelihood); and the soft-convergence test, which
  required a relative change below `rel_tol` (1e-9), now uses
  `sqrt(rel_tol)`, the scale at which these runs actually flatten out. A
  genuine failure – a run that cannot take a single step – is still
  reported as code 2.

  Cost: the fixed-effects path is unaffected in results and essentially
  unaffected in speed (+3.2% function evaluations, in 3 of 24 fits, all
  `neglog`; wall clock within noise). Mixed fits that already converged
  use about 50% more function evaluations, which buys the extra accuracy
  above; fits that used to abort naturally cost more now that they run
  to completion.

- Known limitation: supplying `start` equal to the optimum itself gives
  the optimizer no iteration history from which to judge stationarity,
  so it conservatively reports code 2 rather than risk labeling a stall
  as success.

- The optimizer trace (`trace = TRUE`) now prints the objective at full
  double precision and reports the relative change per iteration. At the
  previous six significant digits, successive iterations near the
  optimum printed identically – exactly the regime the trace exists to
  diagnose.

### Testing and documentation

- New `test-inference.R` and `test-distribution-conventions.R`, plus
  regression tests pinning the convergence-reporting behavior in both
  directions.
- The rank cut-off used by the fail-safe covariance is derived from the
  accuracy of the finite-difference Hessian (`sqrt(eps)` on the
  correlation scale) rather than from machine epsilon. With the tighter
  cut the verdict depended on which BLAS computed the Hessian: an
  exactly collinear design was flagged on Linux and passed as full rank
  on Windows.
- The analytic score is now compared directly against `numDeriv` for all
  four mean links (previously validated only indirectly, and only for
  `logit`).
- The benchmark vignette’s accuracy table is generated from the shipped
  results instead of being hard-coded, so it cannot drift from the
  figures.
- [`simulate()`](https://rdrr.io/r/stats/simulate.html) now carries the
  row names of the model frame (the previous code read
  `names(object$y)`, which is always `NULL`).

## fastsimplexreg 0.2.2

- New `benchmark` vignette comparing `fastsimplexreg` with the CRAN
  packages `simplexreg` and `betareg` on accuracy, speed (scaling to n =
  5e5), the four mean links, real data, and the mixed model, with
  professional ggplot2 figures. Estimates agree with `simplexreg` on
  simulated data; fits 5-13x faster at n \<= 1e5 (logit link). The full
  reproducible study ships in `inst/benchmark/`.

## fastsimplexreg 0.2.1

Stability and performance release.

Stability / correctness:

- Non-convergence is now signaled:
  [`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
  and
  [`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)
  emit a warning and withhold (NA) standard errors when the optimizer
  does not converge, and
  [`summary()`](https://rdrr.io/r/base/summary.html) prints a prominent
  banner. Previously a non-converged fit could return a
  confident-looking coefficient table.
- The mean-link inverse now keeps the analytic score and Hessian
  consistent with the objective at saturation (zeroing the derivatives
  when the mean clamps), fixing near-boundary line-search failures.
- The native BFGS declares soft convergence when the objective is
  already stationary but the gradient cannot be pushed below the
  tolerance (e.g. at the adaptive-quadrature noise floor).
- Malformed cluster offsets now raise a clean R error instead of
  aborting the process; the mixed finite-difference Hessian guards on
  evaluation validity (no more silent zero-variance columns); the
  `nAGQ^q` quadrature grid is capped.

Performance (mixed model):

- Single-pass adaptive quadrature with cached scores and hoisted
  constant terms, and tensor-weight pruning for `q >= 2`. A random-slope
  (`q = 2`) fit that took ~2 minutes now runs in a few seconds.
- Exact symmetrization of the curvature matrix removes spurious Cholesky
  failures and redundant recomputation.

## fastsimplexreg 0.2.0

- New
  [`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md):
  a two-level (nested) simplex mixed model with variable dispersion,
  estimated by adaptive Gauss-Hermite quadrature (AGHQ; `nAGQ = 1` gives
  the Laplace approximation). Gaussian random effects in the mean
  submodel are specified with an lme4-style `random = ~ terms | group`
  bar; the covariance is estimated on an unconstrained log-Cholesky
  scale. The per-cluster inner mode-finding, quadrature and analytic
  score run in C++ and are parallelized over clusters with OpenMP.
- S3 methods for class `"simplex_fast_mixed"`: `print`, `summary`,
  `coef`, `ranef`, `VarCorr` (re-exported from `nlme`), `vcov`,
  `logLik`, `nobs`, `ngrps`, `fitted`, `residuals`, `predict` (with
  `re.form`) and `plot`.
- The vignettes now analyze real data: the `sdac` (CD34+ cell recovery)
  and `retinal` (longitudinal intraocular gas) data sets from
  `simplexreg`.
- A `pkgdown` documentation website, GitHub Actions workflows
  (R-CMD-check, pkgdown, test-coverage), and an MIT license.

## fastsimplexreg 0.1.0

Initial release.

- [`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
  fits simplex regression models with separate submodels for the mean
  and the dispersion via a multi-part `Formula` interface
  (`y ~ x1 + x2 | z1 + z2`), with `logit`, `probit`, `cloglog` and
  `neglog` mean links and a log dispersion link.
- Maximum-likelihood estimation uses an analytic score and a native BFGS
  optimizer implemented in C++ with `RcppArmadillo`, `BLAS`/`LAPACK` and
  optional `OpenMP` parallelism.
- [`dsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  and
  [`rsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  provide the density and random generation for the simplex
  distribution;
  [`simplex_linkinv()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_linkinv.md)
  exposes the mean link inverses.
- A full set of S3 methods for class `"simplex_fast"`, matching the
  conventions of `lm`/`glm`/`betareg` fits:
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html) (Wald),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) (so that
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) work),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html),
  [`deviance()`](https://rdrr.io/r/stats/deviance.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) (response,
  Pearson and deviance),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`simulate()`](https://rdrr.io/r/stats/simulate.html),
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html),
  [`terms()`](https://rdrr.io/r/stats/terms.html),
  [`formula()`](https://rdrr.io/r/stats/formula.html),
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html),
  [`update()`](https://rdrr.io/r/stats/update.html) (multi-part-formula
  aware), [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html).
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
  producing `ggplot2` diagnostic panels (residuals vs fitted, normal
  Q-Q, scale-location, observed vs fitted), optionally combined with
  `patchwork` when installed.
