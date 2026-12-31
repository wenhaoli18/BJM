# A biomarker's mean at every grid point, continuous or ordinal

For the copula density functions:
[`fixed_mean_grid()`](https://wenhaoli18.github.io/BJM/reference/fixed_mean_grid.md)
for a continuous biomarker; for an ordinal one, the linear predictor
\\X(t)\beta\\ of its `clmm()` fit (no intercept; the thresholds take its
place), with all grid points stacked into one
[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) call. The
design is built from the fit's terms (`ordinal_fit_terms()`), so
[`poly()`](https://rdrr.io/r/stats/poly.html),
[`splines::ns()`](https://rdrr.io/r/splines/ns.html)/`bs()` and
[`scale()`](https://rdrr.io/r/base/scale.html) terms keep the training
data's basis, and [`factor()`](https://rdrr.io/r/base/factor.html) its
levels; they used to be recomputed from the patient's rows, which gave
other predictions than the model's. A formula with
[`cut()`](https://rdrr.io/r/base/cut.html), whose breaks no fit records,
is evaluated one grid point at a time, as before.

## Usage

``` r
copula_mean_grid(
  i,
  data_i,
  long_fit_all,
  l_i,
  survival_variable,
  survival_variable_all,
  survival_trans_function,
  fixed_values = list()
)
```

## Value

A `nrow(data_i)` x `length(l_i)` matrix.
