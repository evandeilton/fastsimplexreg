# Longitudinal GEE and zero/one-inflated simplex models

## 1. Beyond independent interior proportions

Standard simplex regression
([`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md))
assumes independent observations strictly inside $`(0, 1)`$. In
practice, proportion data frequently depart from those assumptions in
two ways:

1.  **Repeated measures over time**, where you want population-averaged
    effects without specifying a random-effects distribution.
    [`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md)
    handles this through score-based generalized estimating equations
    (GEE).
2.  **Exact boundary values at $`0`$ or $`1`$** — such as zero
    expenditure, complete task completion, or 100% test accuracy.
    [`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md)
    handles continuous proportions on the closed interval $`[0, 1]`$ by
    combining point masses at $`0`$ and/or $`1`$ with an interior
    simplex model.

For clustered data where cluster-specific random effects are of
interest, see the [mixed-models
vignette](https://evandeilton.github.io/fastsimplexreg/articles/fastsimplexregmixed.md)
([`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)).

## 2. Longitudinal simplex GEE

### Theory: score-based estimating equations

Suppose subject $`i \in \{1, \dots, M\}`$ is observed at times
$`t_{i1} < \dots < t_{in_i}`$, with marginal distribution
$`Y_{ij} \sim \mathrm{Simplex}(\mu_{ij}, \phi_{ij})`$ linked to
covariates by
``` math
g(\mu_{ij}) = x_{ij}^\top \beta, \qquad h(\phi_{ij}) = z_{ij}^\top \gamma.
```
The GEE targets the marginal mean $`\mu_{ij}`$ under this marginal
simplex law: the estimating equation below has mean zero because
$`Y_{ij}`$ is simplex with mean $`\mu_{ij}`$, so, unlike in a linear or
binomial GEE, a correct mean model alone is not enough. The target is
not, in general, the marginal mean $`E(Y_{ij})`$ implied by a simplex
mixed model (`predict(type = "marginal")` of a
[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)
fit), whose marginal distribution is not simplex.

Unlike ordinary Gaussian or binomial GLMs, the simplex variance has no
simple closed form in $`(\mu, \phi)`$, so Song and Tan (2000) and Song,
Qiu, and Tan (2004) construct estimating equations directly from the
marginal simplex score function (see also Zhang, Qiu, and Shi, 2016):
``` math
s_{\mu,ij} = \frac{1}{\phi_{ij}}\,
  \frac{(y_{ij} - \mu_{ij})\,\{\mu_{ij}^2 - 2\mu_{ij} y_{ij} + y_{ij}\}}
       {y_{ij}(1 - y_{ij})\,\mu_{ij}^3(1 - \mu_{ij})^3}.
```
Its exact marginal variance is the Fisher information
``` math
I_{\mu,ij} = \mathrm{Var}(s_{\mu,ij})
  = \frac{1}{\phi_{ij}\,\mu_{ij}^3(1 - \mu_{ij})^3}
    + \frac{3}{\mu_{ij}(1 - \mu_{ij})},
```
so the standardized score residual
$`r_{ij} = s_{\mu,ij} / \sqrt{I_{\mu,ij}}`$ has mean $`0`$ and variance
$`1`$.

### Dependence matrices: $`A_i`$, $`R_i(\alpha)`$, $`V_i(\alpha)`$, bread, and meat

Stacking the $`n_i`$ observations of subject $`i`$ in time order gives
the score vector $`s_{\mu,i} = (s_{\mu,i1}, \dots, s_{\mu,in_i})^\top`$,
the diagonal marginal information matrix
``` math
A_i = \mathrm{diag}(I_{\mu,i1}, \dots, I_{\mu,in_i}),
```
and the mean Jacobian
$`D_i = \mathrm{diag}(\partial \mu_{ij}/\partial \eta_{ij})\, X_i`$.
Within-cluster dependence enters through the **working covariance
matrix**
``` math
V_i(\alpha) = A_i^{1/2}\, R_i(\alpha)\, A_i^{1/2},
```
where $`R_i(\alpha)`$ is an $`n_i \times n_i`$**working correlation
matrix** parameterized by a scalar $`\alpha`$. Since
$`E(-\partial s_{\mu,i}/\partial\beta^\top) = A_i D_i`$, the score-based
GEE for $`\beta`$ (Song, Qiu, and Tan, 2004, eq. 4) is
``` math
\sum_{i=1}^{M} (A_i D_i)^\top V_i(\alpha)^{-1} s_{\mu,i}
  = \sum_{i=1}^{M} \tilde{D}_i^\top R_i(\alpha)^{-1} r_i = \mathbf{0},
\qquad
\tilde{D}_i = A_i^{1/2} D_i, \quad r_i = A_i^{-1/2} s_{\mu,i}.
```
With prior weights, row $`j`$ of $`\tilde{D}_i`$ and of $`r_i`$ is
multiplied by $`\sqrt{w_{ij}}`$, and observations with zero weight are
excluded.

[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md)
supports four working correlation matrices $`R_i(\alpha)`$:

1.  **Independence (`corr = "Ind"`)** — assumes zero correlation across
    visits ($`\alpha = 0`$):
    ``` math
    R_i = I_{n_i}, \qquad R_i^{-1} = I_{n_i}.
    ```
    The mean estimates match the MLE from
    [`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
    and so do the dispersion estimates of a dispersion submodel, while
    the sandwich covariance below still adjusts standard errors for
    clustering.

2.  **Exchangeable / equicorrelated (`corr = "Exc"`)** — assumes every
    pair of observations on the same subject shares the same correlation
    $`\alpha`$, regardless of spacing
    ($`-(n_i - 1)^{-1} < \alpha < 1`$):
    ``` math
    R_i(\alpha) = (1 - \alpha) I_{n_i} + \alpha\,\mathbf{1}_{n_i}\mathbf{1}_{n_i}^\top
    = \begin{pmatrix}
      1      & \alpha & \cdots & \alpha \\
      \alpha & 1      & \cdots & \alpha \\
      \vdots & \vdots & \ddots & \vdots \\
      \alpha & \alpha & \cdots & 1
    \end{pmatrix}.
    ```
    Its inverse has a closed-form Sherman–Morrison formula that is
    applied in $`O(n_i)`$ operations without allocating an
    $`n_i \times n_i`$ matrix:
    ``` math
    R_i(\alpha)^{-1} = \frac{1}{1 - \alpha}\left(
      I_{n_i} - \frac{\alpha}{1 + (n_i - 1)\alpha}\,
      \mathbf{1}_{n_i}\mathbf{1}_{n_i}^\top
    \right).
    ```

3.  **First-order autoregressive (`corr = "AR1"`)** — assumes
    correlation decays geometrically with the lag $`|t_{ij} - t_{ik}|`$
    in integer time units ($`|\alpha| < 1`$), so a missing visit leaves
    a gap of two units; without `time`, $`t_{ij} = j`$. For complete
    visits,
    ``` math
    R_i(\alpha) = \begin{pmatrix}
      1             & \alpha        & \alpha^2      & \cdots & \alpha^{n_i-1} \\
      \alpha        & 1             & \alpha        & \cdots & \alpha^{n_i-2} \\
      \alpha^2      & \alpha        & 1             & \cdots & \alpha^{n_i-3} \\
      \vdots        & \vdots        & \vdots        & \ddots & \vdots         \\
      \alpha^{n_i-1}& \alpha^{n_i-2}& \alpha^{n_i-3}& \cdots & 1
    \end{pmatrix}.
    ```
    Its inverse is symmetric **tridiagonal**, applied in $`O(n_i)`$
    operations (with gaps, the entries use
    $`\alpha^{t_{i,j+1} - t_{ij}}`$ for consecutive visits):
    ``` math
    R_i(\alpha)^{-1} = \frac{1}{1 - \alpha^2}\begin{pmatrix}
      1       & -\alpha       & 0      & \cdots & 0       \\
      -\alpha & 1 + \alpha^2  & -\alpha& \ddots & \vdots  \\
      0       & -\alpha       & \ddots & \ddots & 0       \\
      \vdots  & \ddots        & \ddots & 1 + \alpha^2 & -\alpha \\
      0       & \cdots        & 0      & -\alpha& 1
    \end{pmatrix}.
    ```

4.  **Continuous-time AR(1) (`corr = "CAR1"`)** — generalizes `"AR1"` to
    irregularly spaced timestamps $`t_{ij}`$ ($`0 \le \alpha < 1`$):
    ``` math
    \bigl[R_i(\alpha)\bigr]_{jk} = \alpha^{|t_{ij} - t_{ik}|}.
    ```
    On integer times with $`\hat\alpha > 0`$ the fit equals that of
    `"AR1"`, and $`R_i(\alpha)^{-1}`$ has the same tridiagonal form.
    Times must be distinct within a subject.

Given $`\hat\mu`$, let $`d_{ij} = d(y_{ij}; \hat\mu_{ij})`$ be the unit
deviance, $`E(d_{ij}) = \phi_{ij}`$, and $`p`$ the number of mean
parameters. Constant dispersion uses the bias-corrected moment estimator
$`\hat\phi = \sum_{ij} d_{ij} / (N - p)`$ (Zhang, Qiu, and Shi, 2016,
eq. 10) or, with weights,
$`(\sum w_{ij} d_{ij} / \sum w_{ij})\, N/(N - p)`$. A dispersion
submodel solves
``` math
\sum_{i=1}^{M} \sum_{j=1}^{n_i} \frac{\partial \phi_{ij}}{\partial \gamma}\,
  \frac{d_{ij} - \phi_{ij}}{2 \phi_{ij}^2} = \mathbf{0}
```
(Song, Qiu, and Tan, 2004, eq. 6, with
$`\mathrm{Var}(d_{ij}) = 2\phi_{ij}^2`$), which coincides with the
marginal dispersion score.

The correlation parameter solves equation (5) of Song, Qiu, and Tan
(2004), which is equation (17) of Zhang, Qiu, and Shi (2016), with an
identity working covariance. This is the least-squares fit of the
correlation function to the products of standardized residuals over all
pairs of the same subject:
``` math
\hat\alpha = \arg\min_\alpha \sum_{i=1}^{M} \sum_{j<k}
  w_{i,jk}\,\bigl\{r_{ij} r_{ik} - [R_i(\alpha)]_{jk}\bigr\}^2,
\qquad w_{i,jk} = \sqrt{w_{ij} w_{ik}}.
```
For `"Exc"` the solution is the mean product
$`\hat\alpha = \sum w_{i,jk}\, r_{ij} r_{ik} / \sum w_{i,jk}`$. Since
$`\mathrm{Var}(r_{ij}) = 1`$, no residual scale is needed. The pair
weights extend the equation, which is unweighted in the references, and
equal 1 without prior weights; multiplying all weights by a constant
does not change $`\hat\alpha`$.

For `"AR1"` and `"CAR1"` the criterion can have several minima, and
[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md)
returns the global one. Here $`\alpha`$ is the correlation at a lag of
one unit of `time`: measuring time in weeks instead of days turns
$`\alpha`$ into $`\alpha^7`$ and leaves the estimates and standard
errors unchanged. When the estimate falls on the boundary of its range
(for example $`\hat\alpha = 0`$ for `"CAR1"`, when the residuals show no
positive correlation), the fit gives a warning. When the correlation
does not decay with the lag and the clusters are long, the equations for
$`\beta`$ and $`\alpha`$ may have no joint solution under these two
structures and the fit stops with `convergence = 1`; use `"Exc"` for
such data.

For inference on the joint parameter vector
$`\theta = (\beta^\top, \gamma^\top)^\top`$, let $`U_i(\theta)`$ denote
subject $`i`$’s stacked estimating function (mean block
$`\tilde{D}_i^\top R_i(\alpha)^{-1} r_i`$ and dispersion block
$`Z_i^\top s_{\phi,i}`$).
[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md)
computes both the model-based (“naive”) and Liang–Zeger cluster-robust
(“sandwich”) covariance matrices (Liang and Zeger, 1986):
``` math
\widehat{\mathrm{Cov}}_{\mathrm{naive}}(\hat\theta) = B^{-1},
\qquad
\widehat{\mathrm{Cov}}_{\mathrm{robust}}(\hat\theta) = B^{-1} M B^{-1},
```
where the **bread** $`B`$ and **meat** $`M`$ matrices are
``` math
B = \mathrm{blockdiag}\!\left(
  \sum_{i=1}^{M} \tilde{D}_i^\top R_i(\hat\alpha)^{-1} \tilde{D}_i,\;
  \sum_{i=1}^{M} Z_i^\top W_{\phi,i} Z_i
\right),
\qquad
M = \sum_{i=1}^{M} U_i(\hat\theta)\, U_i(\hat\theta)^\top,
```
with
$`W_{\phi,i} = \mathrm{diag}\{(\partial\phi_{ij}/\partial\eta_{\phi,ij})^2 /
(2\phi_{ij}^2)\}`$, where $`\eta_{\phi,ij} = z_{ij}^\top\gamma`$; under
the log link $`W_{\phi,i} = \tfrac{1}{2} I_{n_i}`$. Because $`M`$
accumulates empirical cluster outer products, $`B^{-1} M B^{-1}`$ stays
consistent even if $`R_i(\alpha)`$ is misspecified, provided the
marginal law is simplex and the mean and dispersion submodels are
correct. $`\hat\beta`$ itself stays consistent under a misspecified
dispersion submodel, and a closer working correlation matrix generally
yields smaller variance for $`\hat\beta`$. The sandwich uses no
small-sample correction and is biased downward when there are few
clusters (Mancl and DeRouen, 2001). Competing working structures and
covariate sets can be compared with criteria that extend Pan (2001) to
both submodels, taking the simplex log-likelihood as quasi-likelihood:
``` math
\mathrm{QIC} = -2\,\ell_{\mathrm{ind}}(\hat\theta)
  + 2\,\mathrm{tr}\!\left(B_{\mathrm{ind}}\,
    \widehat{\mathrm{Cov}}_{\mathrm{robust}}(\hat\theta)\right),
\qquad
\mathrm{QICu} = -2\,\ell_{\mathrm{ind}}(\hat\theta) + 2k,
```
where $`\ell_{\mathrm{ind}}`$ and $`B_{\mathrm{ind}}`$ are evaluated
under working independence and $`k`$ is the number of estimable mean and
dispersion parameters. Use `QIC` to choose among correlation structures
and covariates, and `QICu` to compare nested covariate sets under a
fixed correlation structure.

### Worked example: repeated proportions over time

To illustrate correlated longitudinal proportions, we simulate 60
subjects observed across 5 visits, inducing AR(1) dependence through a
Gaussian copula mapped onto exact simplex marginals via
[`qsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md):

``` r

set.seed(101)
M <- 60
ni <- 5
rho_true <- 0.65
Sigma_ar1 <- rho_true ^ abs(outer(seq_len(ni), seq_len(ni), "-"))
L <- chol(Sigma_ar1)

dat_gee <- data.frame(
  subject = factor(rep(seq_len(M), each = ni)),
  visit   = rep(seq_len(ni), times = M),
  x       = rnorm(M * ni),
  z       = rnorm(M * ni)
)
mu_true  <- simplex_linkinv(0.2 + 0.6 * dat_gee$x, link = "logit")
phi_true <- exp(-0.4 + 0.3 * dat_gee$z)

u_corr <- numeric(M * ni)
for (i in seq_len(M)) {
  idx <- ((i - 1) * ni + 1):(i * ni)
  u_corr[idx] <- pnorm(as.numeric(rnorm(ni) %*% L))
}
dat_gee$y <- qsimplex(u_corr, mu = mu_true, phi = phi_true, n_threads = 1L)
head(dat_gee)
#>   subject visit          x          z         y
#> 1       1     1 -0.3260365 -1.1658569 0.4677453
#> 2       1     2  0.5524619 -0.2397987 0.5361665
#> 3       1     3 -0.6749438  1.1843827 0.3329366
#> 4       1     4  0.2143595  0.2075084 0.4528625
#> 5       1     5  0.3107692 -0.0436326 0.4683585
#> 6       2     1  1.1739663 -0.9710775 0.5351891
```

We fit independence, exchangeable, and AR(1) working correlation
structures with a variable-dispersion submodel and compare them by
`QIC`:

``` r

fit_ind <- fastsimplexgee(y ~ x | z, id = subject, time = visit,
                          data = dat_gee, corr = "Ind", n_threads = 1L)
fit_exc <- fastsimplexgee(y ~ x | z, id = subject, time = visit,
                          data = dat_gee, corr = "Exc", n_threads = 1L)
fit_ar1 <- fastsimplexgee(y ~ x | z, id = subject, time = visit,
                          data = dat_gee, corr = "AR1", n_threads = 1L)

data.frame(
  corr  = c("Ind", "Exc", "AR1"),
  alpha = round(c(fit_ind$alpha, fit_exc$alpha, fit_ar1$alpha), 3),
  QIC   = round(c(fit_ind$QIC,   fit_exc$QIC,   fit_ar1$QIC), 2),
  QICu  = round(c(fit_ind$QICu,  fit_exc$QICu,  fit_ar1$QICu), 2)
)
#>   corr alpha     QIC    QICu
#> 1  Ind 0.000 -671.56 -677.27
#> 2  Exc 0.452 -671.57 -677.10
#> 3  AR1 0.642 -671.73 -676.82
```

The `QIC` values differ by less than 0.5, so they do not separate the
three structures in this sample; `QICu` is meant for comparing covariate
sets, not correlation structures. The AR(1) estimate of $`\alpha`$ is
the lag-1 correlation of the score residuals, which is close to, but not
equal to, the copula parameter 0.65.
[`summary()`](https://rdrr.io/r/base/summary.html) reports
cluster-robust standard errors by default (pass `type = "naive"` for
model-based standard errors):

``` r

summary(fit_ar1)
#> 
#> Call:
#> fastsimplexgee(formula = y ~ x | z, id = subject, time = visit, 
#>     data = dat_gee, corr = "AR1", n_threads = 1L)
#> 
#> Quantile residuals:
#>      Min       1Q   Median       3Q      Max 
#> -3.08917 -0.58284  0.00790  0.57274  2.45414 
#> 
#> Coefficients (mean model with logit link; robust sandwich SEs):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.16490    0.03133   5.264 1.41e-07 ***
#> x            0.60150    0.01472  40.849  < 2e-16 ***
#> 
#> Coefficients (dispersion model with log link; robust sandwich SEs):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.59188    0.11564  -5.118 3.09e-07 ***
#> z            0.30963    0.09621   3.218  0.00129 ** 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Working correlation: AR1 | alpha: 0.6419 
#> QIC: -671.7 | QICu: -676.8 | Pseudo R-squared: 0.7344 
#> Groups: 60 | Observations: 300 | Iterations: 5 
#> Convergence: 0 - Converged: parameter and correlation tolerances satisfied.
```

Comparing robust and naive standard errors under working independence
shows why cluster-robust inference matters when correlation is ignored:

``` r

cbind(
  robust_Ind = sqrt(diag(vcov(fit_ind, type = "robust"))),
  naive_Ind  = sqrt(diag(vcov(fit_ind, type = "naive"))),
  robust_AR1 = sqrt(diag(vcov(fit_ar1, type = "robust")))
)
#>                   robust_Ind  naive_Ind robust_AR1
#> (Intercept)       0.03210543 0.01912209 0.03132625
#> x                 0.01660788 0.01930141 0.01472482
#> (phi)_(Intercept) 0.11594250 0.08181684 0.11564309
#> (phi)_z           0.09597730 0.08378425 0.09620774
```

When visits occur at irregular time gaps, pass the continuous timestamp
column to `time` with `corr = "CAR1"`:

``` r

dat_gee$time_irreg <- dat_gee$visit + rep(c(0, 0.2, 0.8, 1.5, 2.7), times = M)
fit_car1 <- fastsimplexgee(y ~ x | z, id = subject, time = time_irreg,
                           data = dat_gee, corr = "CAR1", n_threads = 1L)
c(alpha_CAR1 = round(fit_car1$alpha, 3), QIC = round(fit_car1$QIC, 2))
#> alpha_CAR1        QIC 
#>       0.77    -671.58
```

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) produces up to
five diagnostic panels, including panel 5 comparing the mean products of
the standardized score residuals by lag (by time gap for `"CAR1"`) with
the fitted working correlation. Dashed marks are
$`\pm 1.96/\sqrt{n_k}`$, where $`n_k`$ is the number of pairs at lag
$`k`$:

``` r

plot(fit_ar1, which = c(1, 2, 3, 5))
```

![](gee-and-zois_files/figure-html/gee-plot-1.png)

## 3. Zero-, one-, and zero-one-inflated simplex models

### Theory: orthogonal mixture factorization

When proportions live on the closed interval $`[0, 1]`$ and include
exact zeros and/or exact ones, an interior simplex density cannot assign
positive probability to the endpoints. Following the mixture
construction of Ospina and Ferrari (2010, 2012) paired with the simplex
distribution (Barndorff-Nielsen and Jorgensen, 1991),
[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md)
defines a three-component mixture with point masses
$`\pi_{0,i} = P(Y_i = 0)`$ and $`\pi_{1,i} = P(Y_i = 1)`$:
``` math
f_{\mathrm{ZOIS}}(y_i; \mu_i, \phi_i, \pi_{0,i}, \pi_{1,i}) =
\begin{cases}
  \pi_{0,i}, & y_i = 0, \\
  (1 - \pi_{0,i} - \pi_{1,i})\, f_{\mathrm{simplex}}(y_i; \mu_i, \phi_i), & 0 < y_i < 1, \\
  \pi_{1,i}, & y_i = 1.
\end{cases}
```
The overall expected value combines the boundary mass at $`1`$ and the
weighted conditional interior mean:
``` math
E[Y_i] = \pi_{1,i} + (1 - \pi_{0,i} - \pi_{1,i})\,\mu_i.
```

Up to four submodels are specified with a multi-part `Formula`:

``` r

fastsimplexzois(y ~ mu_terms | phi_terms | zero_terms | one_terms, data = dat)
```

The active boundary structure is detected automatically from the
observed response:

- **Zero-inflated only (ZIS, $`\pi_1 \equiv 0`$)**: binary logistic
  regression $`\mathrm{logit}(\pi_{0,i}) = w_{0,i}^\top \alpha_0`$.
- **One-inflated only (OIS, $`\pi_0 \equiv 0`$)**: binary logistic
  regression $`\mathrm{logit}(\pi_{1,i}) = w_{1,i}^\top \alpha_1`$.
- **Zero-and-one-inflated (ZOIS)**: three-category multinomial logistic
  regression with the interior $`(0, 1)`$ as reference category,
  guaranteeing $`\pi_{0,i} + \pi_{1,i} < 1`$ identically:
  ``` math
  \pi_{0,i} = \frac{e^{\eta_{0,i}}}{1 + e^{\eta_{0,i}} + e^{\eta_{1,i}}},
  \qquad
  \pi_{1,i} = \frac{e^{\eta_{1,i}}}{1 + e^{\eta_{0,i}} + e^{\eta_{1,i}}},
  ```
  where $`\eta_{0,i} = w_{0,i}^\top \alpha_0`$ and
  $`\eta_{1,i} = w_{1,i}^\top \alpha_1`$.

Because the interior parameters $`(\beta, \gamma)`$ and the boundary
parameters $`(\alpha_0, \alpha_1)`$ are variation-independent, the joint
log-likelihood factorizes exactly:
``` math
\ell(\beta, \gamma, \alpha_0, \alpha_1)
  = \ell_{\mathrm{interior}}(\beta, \gamma)
  + \ell_{\mathrm{boundary}}(\alpha_0, \alpha_1).
```
As a consequence, with `type = "ML"` the joint maximum likelihood
estimator is the combination of the interior simplex fit
([`fastsimplexreg.fit()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
supporting all mean and dispersion links, weights, and offsets) and the
damped Newton–Raphson boundary fit in C++, the joint log-likelihood is
their exact sum, and the joint covariance matrix is block diagonal. With
`type = "REML"`, the interior dispersion is estimated by Cox–Reid REML
and the reported log-likelihood is evaluated at those estimates.

For diagnostics across mixed discrete-continuous responses,
`residuals(fit, type = "quantile")` computes randomized quantile
residuals (Dunn and Smyth, 1996):
``` math
u_i =
\begin{cases}
  U_i \sim \mathrm{Uniform}(0, \hat\pi_{0,i}), & y_i = 0, \\
  \hat\pi_{0,i} + (1 - \hat\pi_{0,i} - \hat\pi_{1,i})\,
    F_{\mathrm{simplex}}(y_i; \hat\mu_i, \hat\phi_i), & 0 < y_i < 1, \\
  U_i \sim \mathrm{Uniform}(1 - \hat\pi_{1,i}, 1), & y_i = 1,
\end{cases}
\qquad
r_i^{Q} = \Phi^{-1}(u_i),
```
which are approximately standard normal when the full mixture is well
specified.

### Worked example: proportions with exact zeros and ones

We simulate 400 observations on $`[0, 1]`$ where covariate `x` shifts
both the interior mean and the zero/one boundary probabilities, and `z`
drives interior dispersion:

``` r

set.seed(202)
n <- 400
dat_z <- data.frame(x = rnorm(n), z = rnorm(n))

eta0 <- -1.7 - 0.8 * dat_z$x
eta1 <- -1.9 + 0.9 * dat_z$x
denom <- 1 + exp(eta0) + exp(eta1)
pi0 <- exp(eta0) / denom
pi1 <- exp(eta1) / denom

mu_z  <- simplex_linkinv(0.1 + 0.6 * dat_z$x, link = "logit")
phi_z <- exp(-0.3 + 0.4 * dat_z$z)
y_int <- rsimplex(n, mu = mu_z, phi = phi_z)

u <- runif(n)
dat_z$y <- ifelse(u < pi0, 0, ifelse(u < pi0 + pi1, 1, y_int))
c(zeros = sum(dat_z$y == 0), interior = sum(dat_z$y > 0 & dat_z$y < 1),
  ones = sum(dat_z$y == 1))
#>    zeros interior     ones 
#>       58      281       61
```

Fitting the full four-part model recovers all four submodels cleanly:

``` r

zfit <- fastsimplexzois(y ~ x | z | x | x, data = dat_z, n_threads = 1L)
summary(zfit)
#> 
#> Call:
#> fastsimplexzois(formula = y ~ x | z | x | x, data = dat_z, n_threads = 1L)
#> 
#> Zero-one-inflated simplex regression (ML)
#> Boundary counts: zero = 58, interior = 281, one = 61 (total = 400)
#> 
#> Coefficients (mean model with logit link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.09882    0.02041   4.843 1.28e-06 ***
#> x            0.59092    0.02029  29.117  < 2e-16 ***
#> 
#> Coefficients (dispersion model with log link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.46727    0.08476  -5.513 3.53e-08 ***
#> z            0.40430    0.08295   4.874 1.09e-06 ***
#> 
#> Coefficients (zero-inflation model, log(pi0/pi_int), baseline-category logit):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  -1.8832     0.1798 -10.475  < 2e-16 ***
#> x            -0.8521     0.1700  -5.014 5.34e-07 ***
#> 
#> Coefficients (one-inflation model, log(pi1/pi_int), baseline-category logit):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  -1.8505     0.1774 -10.429  < 2e-16 ***
#> x             0.8374     0.1651   5.073 3.92e-07 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Log-likelihood:13.09 (interior:305.1, boundary: -292)
#> AIC: -10.17 | BIC: 21.76 | df: 8 
#> Convergence: 0 - Converged.
```

`predict(..., type = "all")` returns the overall expected value together
with every submodel component on new data, and
[`simulate()`](https://rdrr.io/r/stats/simulate.html) draws replicate
responses on $`[0, 1]`$:

``` r

new_z <- data.frame(x = c(-1.5, 0, 1.5), z = c(0, 0, 0))
round(predict(zfit, newdata = new_z, type = "all"), 3)
#>   response    mu   phi   pi0   pi1
#> 1    0.225 0.313 0.627 0.343 0.028
#> 2    0.521 0.525 0.627 0.116 0.120
#> 3    0.803 0.728 0.627 0.027 0.346

sims <- simulate(zfit, nsim = 2, seed = 1L)
rbind(
  observed = c(zero = mean(dat_z$y == 0), one = mean(dat_z$y == 1), mean = mean(dat_z$y)),
  sim_1    = c(zero = mean(sims$sim_1 == 0), one = mean(sims$sim_1 == 1), mean = mean(sims$sim_1))
)
#>           zero    one      mean
#> observed 0.145 0.1525 0.5210225
#> sim_1    0.130 0.1375 0.5299734
```

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws up to
five diagnostic panels, distinguishing boundary and interior
observations and adding a reliability plot (panel 5) that compares
observed boundary frequencies with mean fitted probabilities, in bins of
the fitted probability. Pass `seed` for reproducible randomized quantile
residuals:

``` r

plot(zfit, which = c(1, 2, 4, 5), seed = 1L)
```

![](gee-and-zois_files/figure-html/zois-plot-1.png)

Part 3 of the formula always models $`P(Y = 0)`$ and part 4 always
models $`P(Y = 1)`$. With zeros only, three parts are enough; with ones
only, write `y ~ x | z | 1 | w`:

``` r

dat_zis <- dat_z[dat_z$y < 1, ]
zis_fit <- fastsimplexzois(y ~ x | z | x, data = dat_zis, n_threads = 1L)
coef(zis_fit)
#>        (Intercept)                  x  (phi)_(Intercept)            (phi)_z 
#>         0.09882394         0.59092177        -0.46726693         0.40429799 
#> (zero)_(Intercept)           (zero)_x 
#>        -1.87973279        -0.83919137
```

## 4. Tidiers and workflow integration

Both `"simplex_gee"` and `"simplex_zois"` register delayed S3 methods
for
[`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html),
[`generics::glance()`](https://generics.r-lib.org/reference/glance.html),
and
[`generics::augment()`](https://generics.r-lib.org/reference/augment.html)
(also re-exported by **broom**), so model tables fit directly into tidy
workflows:

``` r

generics::tidy(fit_ar1, conf.int = TRUE)
#>    component        term   estimate  std.error statistic      p.value
#> 1       mean (Intercept)  0.1648984 0.03132625  5.263907 1.410261e-07
#> 2       mean           x  0.6014978 0.01472482 40.849235 0.000000e+00
#> 3 dispersion (Intercept) -0.5918811 0.11564309 -5.118171 3.085131e-07
#> 4 dispersion           z  0.3096320 0.09620774  3.218369 1.289217e-03
#>     conf.low  conf.high
#> 1  0.1035001  0.2262968
#> 2  0.5726377  0.6303580
#> 3 -0.8185374 -0.3652248
#> 4  0.1210683  0.4981957
generics::glance(zfit)
#>     logLik       AIC      BIC df.residual nobs n.zero n.interior n.one
#> 1 13.08655 -10.17311 21.75861         392  400     58        281    61
```

## References

Barndorff-Nielsen, O. E. and Jorgensen, B. (1991). Some parametric
models on the simplex. *Journal of Multivariate Analysis*, **39**(1),
106–116. <https://doi.org/10.1016/0047-259X(91)90008-P>

Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
*Journal of Computational and Graphical Statistics*, **5**(3), 236–244.
<https://doi.org/10.1080/10618600.1996.10474708>

Liang, K.-Y. and Zeger, S. L. (1986). Longitudinal data analysis using
generalized linear models. *Biometrika*, **73**(1), 13–22.
<https://doi.org/10.1093/biomet/73.1.13>

Mancl, L. A. and DeRouen, T. A. (2001). A covariance estimator for GEE
with improved small-sample properties. *Biometrics*, **57**(1), 126–134.
<https://doi.org/10.1111/j.0006-341X.2001.00126.x>

Ospina, R. and Ferrari, S. L. P. (2010). Inflated beta distributions.
*Statistical Papers*, **51**(1), 111–126.
<https://doi.org/10.1007/s00362-008-0125-4>

Ospina, R. and Ferrari, S. L. P. (2012). A general class of zero-or-one
inflated beta regression models. *Computational Statistics & Data
Analysis*, **56**(6), 1609–1623.
<https://doi.org/10.1016/j.csda.2011.10.005>

Pan, W. (2001). Akaike’s information criterion in generalized estimating
equations. *Biometrics*, **57**(1), 120–125.
<https://doi.org/10.1111/j.0006-341X.2001.00120.x>

Song, P. X.-K. and Tan, M. (2000). Marginal models for longitudinal
continuous proportional data. *Biometrics*, **56**(2), 496–502.
<https://doi.org/10.1111/j.0006-341X.2000.00496.x>

Song, P. X.-K., Qiu, Z. and Tan, M. (2004). Modelling heterogeneous
dispersion in marginal models for longitudinal proportional data.
*Biometrical Journal*, **46**(5), 540–553.
<https://doi.org/10.1002/bimj.200110052>

Zhang, P., Qiu, Z. and Shi, C. (2016). simplexreg: An R package for
regression analysis of proportional data using the simplex distribution.
*Journal of Statistical Software*, **71**(11), 1–21.
<https://doi.org/10.18637/jss.v071.i11>
