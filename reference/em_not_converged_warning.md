# Warn that the exact EM stopped at max_iter

For `fitBJM(method = "em")`, right- or interval-censored. EM is slow
where the random-effects covariance is nearly singular, which the
warning then says: a condition number above 1e4, or a correlation beyond
+/-0.99, which the condition number misses when the variances are alike
(two equal variances correlated 0.998 give 999).

## Usage

``` r
em_not_converged_warning(max_iter, D)
```

## Arguments

- max_iter:

  The iteration limit.

- D:

  The random-effects covariance of the last fit.
