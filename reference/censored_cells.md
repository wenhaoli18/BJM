# Cells of a censored subject's event time

The survival sub-model's distribution of \\T\\ given \\T \> C\\: its
Breslow jumps in \\(C, \tau\]\\, merged into at most `n_grid` cells of
about equal probability (each at its probability-weighted mean time),
and the probability beyond \\\tau\\ at \\\tau\\. Given \\T \> C\\, \\T\\
survives to \\t\\ with probability \\\exp(-r (\Lambda_0(t) -
\Lambda_0(C)))\\, or, averaged over a gamma frailty with `shape` \\a\\
and `rate` \\b\\ (the patient's frailty given all of their episodes,
this one censored at \\C\\), \\(1 + r (\Lambda_0(t) - \Lambda_0(C)) /
b)^{-a}\\.

A cap beyond the last tabulated time (`event_time_cap` larger than the
last follow-up, or `Inf`) leaves a stretch with no Breslow jumps, where
the baseline is extrapolated
([`cumulative_baseline_at()`](https://wenhaoli18.github.io/BJM/reference/cumulative_baseline_at.md)).
Its probability is spread over `n_tail` cells of equal probability; with
`tau = Inf` they reach out to where the conditional survival falls below
`tail_prob` (at most `max_multiple` times the last time), the rest going
to the last cell. Earlier this stretch got no cell: its probability was
dropped and the rest renormalized, and with `tau = Inf` (where \\S(\tau)
= 0\\) every censored subject was placed in \\(C, \tau\]\\.

## Usage

``` r
censored_cells(
  cbh,
  C,
  r,
  tau,
  n_grid,
  shape = NULL,
  rate = NULL,
  n_tail = 10,
  tail_prob = 1e-04,
  max_multiple = 20
)
```

## Arguments

- cbh:

  Baseline cumulative hazard (columns `hazard`, `time`), ordered by
  time.

- C:

  Censoring time.

- r:

  Relative hazard, \\\exp(\eta)\\.

- tau:

  The event-time cap.

- n_grid:

  Largest number of cells in \\(C, \tau\]\\ within the table.

- shape, rate:

  The frailty's distribution (`NULL` or `NA`: no frailty).

- n_tail:

  Number of cells beyond the table's last time, when `tau` lies beyond
  it.

- tail_prob, max_multiple:

  See Description.

## Value

A list with `t` and `p` (summing to 1) and, with a frailty, `score` and
`variance`: the mean and variance of the log frailty given that \\T\\
falls in the cell (`NA` where they are the patient's own, given \\T \>
C\\; see
[`frailty_cell_moments()`](https://wenhaoli18.github.io/BJM/reference/frailty_cell_moments.md)).
Given \\T \> \tau\\, the frailty is gamma with shape \\a\\ and rate
\\b + r (\Lambda_0(\tau) - \Lambda_0(C))\\. Averaged over the cells,
they are the patient's own.
