# One ordinal::clmm() fit for fit_marginal_ordinal()

With a probit link, the inner updates of the random effects quiet, and
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) allowed `iter_max`
iterations (see
[`fit_marginal_ordinal()`](https://wenhaoli18.github.io/BJM/reference/fit_marginal_ordinal.md)).

## Usage

``` r
clmm_fit(formula, data, start = NULL, Hess = TRUE, iter_max = 150)
```

## Arguments

- formula:

  The model formula, with its random-effects term.

- data:

  The data.

- start:

  Starting values in `clmm()`'s format, or `NULL`.

- Hess:

  Whether to compute the Hessian.

- iter_max:

  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html)'s iteration limit
  (its default is 150); it may evaluate the function twice as often.

## Value

The fit, or the error it gave.
