# Summary method for `longitudinalSub.BJM` objects

Like `print` but adds per-outcome random-effects variance components and
the full correlation matrix of D. For the longitudinal sub-model of a
[`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fit by
exact EM, the per-outcome variance components are left out: the mixed
models still hold the starting fit's, while D (`Sigma_fit`) is the EM's.

## Usage

``` r
# S3 method for class 'longitudinalSub.BJM'
summary(object, digits = 4, ...)
```

## Arguments

- object:

  A `longitudinalSub.BJM` object.

- digits:

  Number of significant digits. Default is 4.

- ...:

  Additional arguments (currently unused).

## Value

Invisibly returns a list of per-outcome `summary.lme` objects. For a fit
by exact EM their fixed effects are the EM's, but their log-likelihood,
residuals and random effects are the starting fit's (the EM fit's
residuals and random effects are in `em_diagnostics` and drawn by
[`plot()`](https://rdrr.io/r/graphics/plot.default.html)).
