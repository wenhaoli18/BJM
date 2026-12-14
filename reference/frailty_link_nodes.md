# Integration nodes for the log frailty

A grid of `Q` equally spaced values \\c_q\\ of the log frailty for each
patient (one column each), with the log of the prior mass of each, from
the patient's gamma(`shape`, `rate`) frailty distribution given their
earlier episodes (the midpoint rule on the density of \\\log Z\\). The
integrand – that density, the longitudinal density \\\ell(T, c)\\ and
the probability of the event time's interval – is log-concave in \\c\\
at each \\T\\, so a grid spaced at a fraction of its narrowest posterior
standard deviation over its whole support integrates it almost exactly.
The grid covers the frailty distribution given the history and survival
to the prediction time (\\Z \sim\\ gamma(`shape`, `rate` + \\H_s\\), and
one more event), from its \\10^{-7}\\ to its \\1 - 10^{-7}\\ quantile,
widened to take in the conditional posterior mode of \\c\\ (plus 7
standard deviations) at every event time whose posterior weight is
within \\e^{-40}\\ of the largest.

## Usage

``` r
frailty_link_nodes(
  shape,
  rate,
  H_s,
  H_lo,
  H_hi,
  terms,
  spacing = getOption("BJM.frailty_node_spacing", 0.5),
  max_nodes = 400
)
```

## Arguments

- shape, rate:

  Each patient's frailty distribution
  ([`frailty_params()`](https://wenhaoli18.github.io/BJM/reference/frailty_survival.md)).

- H_s, H_lo, H_hi:

  The patients' cumulative hazards at \\Z = 1\\: to the prediction time
  (a vector), and to the lower and upper edge of each event-time
  interval (matrices, one column per patient).

- terms:

  Output of
  [`linked_long_terms()`](https://wenhaoli18.github.io/BJM/reference/linked_long_terms.md).

- spacing:

  The grid spacing, in posterior standard deviations.

- max_nodes:

  Most nodes per patient.

## Value

A list with `c` and `log_weight`, `Q x n` matrices.
