# Invert a baseline cumulative hazard

The smallest time \\t\\ at which the Breslow step function reaches `h`
(so that \\G = \\ `invert_cum_basehaz(H, E / r)` with \\E\\ standard
exponential has survival function \\\exp(-r \Lambda_0(t))\\), continued
past the table's last time by the same linear extrapolation
[`cumulative_baseline_at()`](https://wenhaoli18.github.io/BJM/reference/cumulative_baseline_at.md)
uses; `Inf` where that extrapolation is flat.

## Usage

``` r
invert_cum_basehaz(cum_basehaz, h)
```

## Arguments

- cum_basehaz:

  A data frame with columns `hazard` and `time`.

- h:

  Cumulative hazard values.
