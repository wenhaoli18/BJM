# Start each ordinal fit from the previous one

For [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)'s
stochastic EM, whose iterations refit the same model to data that differ
only in the censored subjects' imputed event times: until the calling
function returns,
[`fit_marginal_ordinal()`](https://wenhaoli18.github.io/BJM/reference/fit_marginal_ordinal.md)
starts each
[`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) fit from
the last fit of the same model.

## Usage

``` r
local_clmm_warm_starts(frame = parent.frame())
```

## Arguments

- frame:

  The calling function's frame.
