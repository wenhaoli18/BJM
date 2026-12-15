# Marginal survival function of T

The survival sub-model's \\S(t \mid x)\\ at each time in `l_i`, for each
patient (the matrix
[`marginalT()`](https://wenhaoli18.github.io/BJM/reference/marginalT.md)
differences): the baseline cumulative hazard of the patient's stratum,
extrapolated past its last time
([`cumulative_baseline_at()`](https://wenhaoli18.github.io/BJM/reference/cumulative_baseline_at.md)),
and with a gamma frailty averaged over the patient's frailty
distribution.
[`prepare_infinity_grid()`](https://wenhaoli18.github.io/BJM/reference/prepare_infinity_grid.md)
also needs the survival probability itself, at the end of its grid.

## Usage

``` r
marginal_survival(data_predict_all, long_fit_all, survival_fit_all, l_i)
```

## Arguments

- data_predict_all:

  This involves a collection of `data.frame` objects for dynamic
  prediction, each corresponding to a distinct longitudinal outcome.
  These data frames should contain the variables specified in
  `long_sub_fixed` and `long_sub_random`. Utilizing a list structure
  allows for the incorporation of multiple longitudinal outcomes, each
  potentially following different measurement protocols. In instances
  where all longitudinal outcomes are recorded at identical time points
  across patients, a singular `data.frame` object may be used in a
  `list`. It is presumed that each data frame is structured in a long
  format.

- long_fit_all:

  Outputs from the model fitting process using the `nlme` package,
  encompassing the results and parameters obtained from the analysis.

- survival_fit_all:

  Results and parameters generated from the model fitting procedure,
  utilizing the `coxph` function. These outputs include the
  comprehensive findings and variables derived from the analysis.

- l_i:

  A vector of time points to calculate the conditional probability.

## Value

A `length(l_i)` x patients matrix.
