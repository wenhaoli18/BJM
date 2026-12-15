# Event times drawn beyond the end of the event-time grid

For a draw in the open cell of the event-time grid, from `upper_bound`
to infinity (see
[`prepare_infinity_grid()`](https://wenhaoli18.github.io/BJM/reference/prepare_infinity_grid.md)):
event times from the survival sub-model given \\T \>\\ `upper_bound`.
The cell's weight evaluates the other sub-models at its lower edge, so
within it the event time follows the survival sub-model alone. The
baseline cumulative hazard (the same step function and linear
extrapolation as
[`cumulative_baseline_at()`](https://wenhaoli18.github.io/BJM/reference/cumulative_baseline_at.md))
is inverted
([`invert_cum_basehaz()`](https://wenhaoli18.github.io/BJM/reference/invert_cum_basehaz.md))
at \\H_0(u) + E / (Z e^{lp})\\, \\E\\ standard exponential, \\u\\ =
`upper_bound`. The frailty \\Z\\ is 1 without a frailty term, the given
`z`, or else a draw from the patient's frailty distribution given
survival to \\u\\ (gamma with shape \\a\\ and rate \\b + H_0(u)
e^{lp}\\). `Inf` when the extrapolated hazard is 0 (the event never
comes).

## Usage

``` r
draw_beyond_grid(setup, patient, n, upper_bound, z = NULL)
```

## Arguments

- setup:

  Output of
  [`conditional_survival_setup()`](https://wenhaoli18.github.io/BJM/reference/conditional_survival_setup.md).

- patient:

  The patient's index in `setup$lp`.

- n:

  The number of draws.

- upper_bound:

  The open cell's lower edge.

- z:

  Optional frailty values, one per draw.

## Value

`n` event times.
