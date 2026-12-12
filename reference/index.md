# Package index

## Model fitting

Fit fixed-effects, mixed-effects, longitudinal GEE, and
zero/one-inflated simplex models.

- [`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
  [`fastsimplexreg.fit()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
  : Fit a Fast Simplex Regression with Variable Dispersion
- [`fastsimplexreg.control()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.control.md)
  : Control Parameters for Simplex Regression Estimation
- [`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)
  : Fast Simplex Mixed-Effects Regression with Variable Dispersion
- [`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md)
  : Fast Longitudinal Score-Based Simplex GEE Regression
- [`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md)
  : Fit a Zero/One-Inflated Simplex Regression Model

## The simplex distribution

Density, distribution and quantile functions, random generation, and
mean link transformations.

- [`dsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  [`psimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  [`qsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  [`rsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
  : The Simplex Distribution
- [`simplex_linkinv()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_linkinv.md)
  [`simplex_linkfun()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_linkinv.md)
  : Simplex Mean Link Functions and Their Inverses

## S3 methods: fixed-effects fits

Methods for objects of class simplex_fast.

- [`coef(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`vcov(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`logLik(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`nobs(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`AIC(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`BIC(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`fitted(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`residuals(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`deviance(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`anova(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`extractAIC(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`hatvalues(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`cooks.distance(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`estfun(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`bread(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`model.matrix(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`terms(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`formula(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`model.frame(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`update(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`weights(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  [`confint(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-methods.md)
  : Extractor Methods for Simplex Regression Fits
- [`tidy(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-tidiers.md)
  [`glance(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-tidiers.md)
  [`augment(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-tidiers.md)
  [`tidy(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-tidiers.md)
  [`glance(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-tidiers.md)
  [`augment(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast-tidiers.md)
  : Tidying Methods for Simplex Regression Fits
- [`summary(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_fast.md)
  [`print(`*`<summary.simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_fast.md)
  : Summarize a Simplex Regression Fit
- [`print(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/print.simplex_fast.md)
  : Print a Simplex Regression Fit
- [`predict(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_fast.md)
  : Predictions from a Simplex Regression Fit
- [`plot(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_fast.md)
  : Diagnostic Plots for a Simplex Regression Fit
- [`simulate(`*`<simplex_fast>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simulate.simplex_fast.md)
  : Simulate Responses from a Simplex Regression Fit

## S3 methods: mixed-effects fits

Methods for objects of class simplex_fast_mixed.

- [`AIC(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`BIC(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`coef(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`fixef(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`vcov(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`weights(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`confint(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`logLik(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`nobs(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`fitted(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`residuals(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`deviance(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`anova(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`extractAIC(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`model.matrix(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`terms(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`formula(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`model.frame(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`update(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`simulate(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`ranef(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  [`VarCorr(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)
  : Extractor Methods for Simplex Mixed-Model Fits
- [`print(`*`<VarCorr.simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/print.VarCorr.simplex_fast_mixed.md)
  : Print a Simplex Mixed-Model Variance-Covariance Matrix
- [`summary(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_fast_mixed.md)
  [`print(`*`<summary.simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_fast_mixed.md)
  : Summarize a Simplex Mixed-Model Fit
- [`print(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/print.simplex_fast_mixed.md)
  : Print a Simplex Mixed-Model Fit
- [`predict(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_fast_mixed.md)
  : Predictions from a Simplex Mixed-Model Fit
- [`plot(`*`<simplex_fast_mixed>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_fast_mixed.md)
  : Diagnostic Plots for a Simplex Mixed-Model Fit
- [`ngrps()`](https://evandeilton.github.io/fastsimplexreg/reference/ngrps.md)
  : Number of Groups in a Mixed-Model Fit
- [`reexports`](https://evandeilton.github.io/fastsimplexreg/reference/reexports.md)
  [`fixef`](https://evandeilton.github.io/fastsimplexreg/reference/reexports.md)
  [`ranef`](https://evandeilton.github.io/fastsimplexreg/reference/reexports.md)
  [`VarCorr`](https://evandeilton.github.io/fastsimplexreg/reference/reexports.md)
  : Objects exported from other packages

## S3 methods: longitudinal GEE fits

Methods for objects of class simplex_gee.

- [`coef(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-methods.md)
  [`vcov(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-methods.md)
  [`confint(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-methods.md)
  [`fitted(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-methods.md)
  [`residuals(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-methods.md)
  [`deviance(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-methods.md)
  [`nobs(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-methods.md)
  [`ngrps(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-methods.md)
  [`formula(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-methods.md)
  [`terms(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-methods.md)
  [`model.frame(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-methods.md)
  [`model.matrix(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-methods.md)
  [`update(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-methods.md)
  [`weights(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-methods.md)
  : Extractor Methods for Simplex GEE Fits
- [`tidy(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-tidiers.md)
  [`glance(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-tidiers.md)
  [`augment(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_gee-tidiers.md)
  : Tidying Methods for Simplex GEE Fits
- [`summary(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_gee.md)
  [`print(`*`<summary.simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_gee.md)
  : Summarize a Simplex GEE Fit
- [`print(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/print.simplex_gee.md)
  : Print a Simplex GEE Fit
- [`predict(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_gee.md)
  : Predictions from a Simplex GEE Fit
- [`plot(`*`<simplex_gee>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_gee.md)
  : Diagnostic Plots for a Simplex GEE Fit

## S3 methods: zero/one-inflated fits

Methods for objects of class simplex_zois.

- [`coef(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  [`vcov(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  [`confint(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  [`logLik(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  [`nobs(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  [`AIC(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  [`BIC(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  [`extractAIC(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  [`anova(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  [`fitted(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  [`formula(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  [`terms(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  [`model.frame(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  [`update(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  [`weights(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
  : Extractor Methods for Zero/One-Inflated Simplex Fits
- [`tidy(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-tidiers.md)
  [`glance(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-tidiers.md)
  [`augment(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-tidiers.md)
  : Tidying Methods for Zero/One-Inflated Simplex Fits
- [`summary(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_zois.md)
  [`print(`*`<summary.simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_zois.md)
  : Summarize a Zero/One-Inflated Simplex Fit
- [`print(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/print.simplex_zois.md)
  : Print a Zero/One-Inflated Simplex Fit
- [`predict(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_zois.md)
  : Predictions from a Zero/One-Inflated Simplex Fit
- [`plot(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_zois.md)
  : Diagnostic Plots for a Zero/One-Inflated Simplex Fit
- [`residuals(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/residuals.simplex_zois.md)
  : Residuals for a Zero/One-Inflated Simplex Fit
- [`simulate(`*`<simplex_zois>`*`)`](https://evandeilton.github.io/fastsimplexreg/reference/simulate.simplex_zois.md)
  : Simulate Responses from a Zero/One-Inflated Simplex Fit

## Package

- [`fastsimplexreg-package`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg-package.md)
  : fastsimplexreg: Fast Simplex Regression with Variable Dispersion
