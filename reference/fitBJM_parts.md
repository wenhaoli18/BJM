# Take the sub-models and settings from a fitBJM fit

[`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md),
[`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md),
[`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
and
[`calibrationPlot()`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md)
take a [`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
fit in place of `long_fit_all`. The fit then supplies
`survival_fit_all`, which must be left out, and `time_variable`,
`survival_variable_all` and `survival_trans_function`, which may be left
out or given as in the fit.

## Usage

``` r
fitBJM_parts(
  fit,
  survival_fit_all,
  time_variable,
  survival_variable_all,
  survival_trans_function,
  caller
)
```

## Arguments

- fit:

  A `fitBJM` fit.

- survival_fit_all, time_variable, survival_variable_all,
  survival_trans_function:

  The caller's arguments, passed on whether missing or not.

- caller:

  The calling function's name, for the error message.

## Value

A list with `long_fit_all`, `survival_fit_all`, `time_variable`,
`survival_variable_all` and `survival_trans_function`.
