# Benchmarks: fastsimplexreg vs simplexreg and betareg

## What this compares, and how to read it

`fastsimplexreg` aims to be a fast, modern implementation of **simplex
regression** for proportions in $`(0, 1)`$. This article benchmarks it
against two packages for bounded responses, `betareg` (on CRAN) and
`simplexreg` (archived on CRAN), and is explicit about what each
comparison does and does not prove:

- **vs [`simplexreg`](https://CRAN.R-project.org/package=simplexreg)**
  (archived on CRAN) — both packages fit a simplex model, so they can be
  compared on **both accuracy and speed**. Sections 1 and 4 show where
  the estimates agree and where they do not.
- **vs [`betareg`](https://CRAN.R-project.org/package=betareg)** — the
  *beta* distribution, a different model. This is a fair **speed /
  capability** comparator (both fit mean-and-dispersion regressions for
  $`(0,1)`$ data) but **not** an accuracy comparator, because the
  likelihoods differ.
- **Mixed models** —
  [`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)
  is benchmarked on its own scaling; other fitters were not timed
  (Section 5).

A deliberate omission: we **never** compare log-likelihoods across
packages. On the very same fit where the coefficients agree to seven
digits, the reported `logLik` values differ in sign and magnitude,
because the packages use different additive conventions (and `betareg`
is a different family). Accuracy is judged through coefficient
agreement.

*All results are precomputed with `fastsimplexreg` 0.2.1, `simplexreg`
1.3 and `betareg` 3.2.4 (R version 4.5.2 (2025-10-31), OpenBLAS 0.3.26;
24 cores; seed 20260712; run on 2026-07-12). The timings refer to these
versions only. Each package receives the identical data per cell;
`fastsimplexreg` is timed single-core and at 4 threads, and the
single-core number is always shown.*

## 1. Accuracy on simulated data

Fitting the identical simplex model (logit mean with two covariates, log
dispersion with one) on simulated data, `fastsimplexreg` and
`simplexreg` return the same estimates. The largest coefficient
difference is 7.8e-7 (at $`n = 500`$) and it *shrinks* as $`n`$ grows,
to 1.1e-9 at $`n = 8000`$.

| $`n`$ | max \|coef diff\| | fastsimplexreg | simplexreg | speed-up |
|------:|:-----------------:|:--------------:|:----------:|:--------:|
|   500 |      7.8e-07      |    0.0030 s    |  0.0335 s  |  11.2×   |
|  2000 |      7.6e-08      |    0.0080 s    |  0.1015 s  |  12.7×   |
|  8000 |      1.1e-09      |    0.0600 s    |  0.5480 s  |   9.1×   |

![](benchmark_files/figure-html/fig-accuracy-1.png)

## 2. Scaling: the workhorse comparison

The central question — how does fit time grow with the sample size?
Every package is fed the same $`(0,1)`$ data and the same
mean-and-dispersion model, for $`n = 200`$ up to $`500{,}000`$.

![](benchmark_files/figure-html/fig-scaling-1.png)

|  $`n`$ | fast (1t) | fast (4t) | simplexreg | betareg | simplexreg / fast | betareg / fast |
|-------:|:---------:|:---------:|:----------:|:-------:|:-----------------:|:--------------:|
|    200 |  0.0020   |  0.0020   |   0.0150   | 0.0070  |       7.5×        |      3.5×      |
|   1000 |  0.0050   |  0.0030   |   0.0630   | 0.0220  |       12.6×       |      4.4×      |
|   5000 |  0.0360   |  0.5160   |   0.4830   | 0.0945  |       13.4×       |      2.6×      |
|  20000 |  0.1490   |  0.5970   |   1.0600   | 0.3600  |       7.1×        |      2.4×      |
| 100000 |  0.8370   |  1.4480   |   4.4300   | 1.9540  |       5.3×        |      2.3×      |
| 500000 |   17.28   |  3.2475   |   20.94    | 8.6075  |       1.2×        |      0.5×      |

With `fastsimplexreg` 0.2.1 at a single thread and a logit link, the fit
is **5.3–13.4× faster than `simplexreg`** and **2.3–4.4× faster than
`betareg`** for $`n`$ up to $`10^5`$. At $`n = 5\times10^5`$ the
single-thread advantage is much smaller: **1.2×** over `simplexreg`, and
`fastsimplexreg` took about twice as long as `betareg`. The scaling is
near-linear up to $`10^5`$ (log-log slope $`\approx 1.0`$); the
competitors have slightly lower slopes (about 0.9) but larger constant
factors.

![](benchmark_files/figure-html/fig-speedup-1.png)

Two points to note. First, **multithreading is a scale-up story, not a
free win**: at $`n = 5000`$, $`20000`$ and $`10^5`$ four threads are
*slower* than one (0.52 s against 0.04 s, 0.60 s against 0.15 s, and
1.45 s against 0.84 s), and the payoff appears at large scale (at
$`n = 5\times10^5`$ the 4-thread run, 3.25 s, is the fastest of all
four). The timed version, 0.2.1, computes the linear predictors through
BLAS, whose own threading affects these numbers. Second, the
**single-thread $`n = 5\times10^5`$ cell** took 17.3 s against 0.84 s at
$`n = 10^5`$ (21 times longer for 5 times the data, two repetitions),
and we draw no advantage from it — only the 4-thread result there
supports a claim.

## 3. All four mean links

`fastsimplexreg` supports `logit`, `probit`, `cloglog` and `neglog` mean
links. At $`n = 3000`$ every fit converges in both packages, and
`fastsimplexreg` is consistently faster.

![](benchmark_files/figure-html/fig-links-1.png)

## 4. Real data

On the three standard datasets from `betareg` — `GasolineYield`,
`ReadingSkills` and `FoodExpenditure` — all three packages fit a
constant-dispersion model successfully, and `fastsimplexreg` is at least
as fast as both references. The `fastsimplexreg` and `simplexreg` fitted
means have correlation 1.00 on every dataset and the mean coefficients
agree, but the two packages do **not** return the same dispersion
intercept:

| data set | $`n`$ | $`p`$ | max \|mean coef diff\| | dispersion intercept, fastsimplexreg | dispersion intercept, simplexreg | simplexreg − fastsimplexreg | $`\log\{n/(n-p)\}`$ |
|:---|:--:|:--:|:--:|:--:|:--:|:--:|:--:|
| GasolineYield | 32 | 2 | 7.9e-08 | 0.912 | 0.977 | 0.0645 | 0.0645 |
| ReadingSkills | 44 | 3 | 3.5e-06 | 3.443 | 3.513 | 0.0706 | 0.0706 |
| FoodExpenditure | 38 | 3 | 1.8e-08 | -0.289 | -0.207 | 0.0822 | 0.0822 |

The dispersion intercepts are on the log scale. The gap equals
$`\log\{n/(n-p)\}`$, with $`p`$ the number of mean coefficients, which
corresponds to dividing the deviance by the residual degrees of freedom,
the bias-corrected estimator of Zhang, Qiu and Shi (2016, eq. 10). In
[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
Cox-Reid REML (`type = "REML"`) with constant dispersion gives
$`\hat\phi = D(\hat\mu)/(n-p)`$, which is this rescaled estimate.
`simplexreg` is archived on CRAN and is not a dependency of this
package. Identical estimates are therefore shown only on the simulated
data of Section 1, where the dispersion depends on a covariate and the
estimates agree.

![](benchmark_files/figure-html/fig-realdata-1.png)

These datasets are tiny ($`n \le 44`$) with millisecond fit times, so
the real-data speed-ups are directionally consistent rather than precise
multipliers.

## 5. Scaling of the mixed model

Simplex mixed models can also be fitted with other CRAN packages:
`gamlss` with the `SIMPLEX()` family and `re()` or `random()` random
effects (by penalized quasi-likelihood), and
`GLMMadaptive::mixed_model()` with a user-written simplex family (by
adaptive Gauss-Hermite quadrature). Beta mixed models are available in
`glmmTMB` and `GLMMadaptive`. These were not included in the timings, so
this section shows
[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)
scaling on its own: a random-intercept model with 8 observations per
cluster, across $`J \in \{50, 200, 1000\}`$ clusters and
$`\texttt{nAGQ} \in \{1, 7, 15\}`$.

![](benchmark_files/figure-html/fig-mixed-1.png)

The timings refer to `fastsimplexreg` 0.2.1 only. Cells that did not
converge are excluded from the figure: $`J = 1000`$, `nAGQ = 1`.

The cost grows **linearly in the number of clusters**, **higher-order
quadrature is nearly free** (raising `nAGQ` from 7 to 15 adds only a few
percent), and four threads give a steady **~2×** speed-up.

## Bottom line

- **vs `simplexreg`** (`fastsimplexreg` 0.2.1, single thread): the same
  estimates on simulated data (max coefficient difference
  $`7.8\times10^{-7}`$), **5.3–13.4× faster** for $`n`$ up to $`10^5`$
  (logit link) and 1.2× at $`n = 5\times10^5`$. On the real data sets
  the fitted means agree but the dispersion intercepts differ by
  0.065–0.082, which equals $`\log\{n/(n-p)\}`$ (Section 4).
- **vs `betareg`** (a different, beta model; speed only): **2.3–4.4×
  faster** single-thread for $`n`$ up to $`10^5`$ (logit link); at
  $`n = 5\times10^5`$`fastsimplexreg` took about twice as long.
- **Mixed model:** marginal maximum likelihood by adaptive Gauss-Hermite
  quadrature; cost linear in the number of clusters and nearly-free
  higher-order quadrature (`fastsimplexreg` 0.2.1).

## Reproducing the benchmark

The figures above are rendered from precomputed results shipped with the
package (`system.file("extdata", package = "fastsimplexreg")`). The
full, self-contained study that generated them is installed with the
package:

``` r

# The complete benchmark (fits simplexreg / betareg / fastsimplexreg across every
# scenario) and the plotting code:
file.edit(system.file("benchmark", "run_benchmark.R", package = "fastsimplexreg"))
file.edit(system.file("benchmark", "viz_figures.R",  package = "fastsimplexreg"))

# Re-run end to end (requires betareg and simplexreg; simplexreg is archived on
# CRAN and must be installed from the CRAN archive):
source(system.file("benchmark", "run_benchmark.R", package = "fastsimplexreg"))
```

Timings depend on hardware and the BLAS in use; the shipped results were
measured on a 24-core machine with a multi-threaded OpenBLAS, which is
exactly why the single-thread numbers are reported alongside the
threaded ones.
