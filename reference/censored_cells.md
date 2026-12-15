# Cells of a censored subject's event time

The survival sub-model's distribution of \\T\\ given \\T \> C\\: its
Breslow jumps in \\(C, \tau\]\\, merged into at most `n_grid` cells of
about equal probability (each at its probability-weighted mean time),
and the probability beyond \\\tau\\ at \\\tau\\.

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

- n_tail:

  Number of cells beyond the table's last time, when `tau` lies beyond
  it.

- tail_prob, max_multiple:

  See Description.

## Value

A list with `t` and `p` (summing to 1).
