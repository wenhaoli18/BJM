# Cells of a censored subject's event time

The survival sub-model's distribution of \\T\\ given \\T \> C\\: its
Breslow jumps in \\(C, \tau\]\\, merged into at most `n_grid` cells of
about equal probability (each at its probability-weighted mean time),
and the probability beyond \\\tau\\ at \\\tau\\.

## Usage

``` r
censored_cells(cbh, C, r, tau, n_grid)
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

  Largest number of cells in \\(C, \tau\]\\.

## Value

A list with `t` and `p` (summing to 1).
