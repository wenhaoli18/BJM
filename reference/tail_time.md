# Time by which conditional survival falls below a threshold

Helper for
[`integration_upper_bound()`](https://wenhaoli18.github.io/BJM/reference/integration_upper_bound.md):
for each linear predictor in `lp`, the earliest time \\t \> s\\ with
\\\exp(-(H_0(t) - H_0(s)) e^{lp}) \<\\ `tail_prob`, where \\H_0\\ is the
tabulated baseline cumulative hazard and, past its last time, the same
linear extrapolation
[`cumulative_baseline_at()`](https://wenhaoli18.github.io/BJM/reference/cumulative_baseline_at.md)
uses. `Inf` if the extrapolated hazard is 0.

## Usage

``` r
tail_time(cum_basehaz, lp, s, tail_prob, frailty = NULL)
```

## Arguments

- cum_basehaz:

  A data frame with columns `hazard` and `time`.

- lp:

  Linear predictors (`reference = "zero"`).

- s:

  The prediction time.

- tail_prob:

  The survival threshold.

- frailty:

  Optional gamma frailty shape and rate per element of `lp` (see
  [`frailty_params()`](https://wenhaoli18.github.io/BJM/reference/frailty_survival.md)):
  the conditional survival is then \\((b + x(t)) / (b + x(s)))^{-a}\\,
  \\x = H_0 e^{lp}\\, whose tail is heavier.

## Value

A numeric vector, one time per element of `lp`.
