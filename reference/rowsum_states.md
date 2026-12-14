# Sums of rows by state, over every state

[`rowsum()`](https://rdrr.io/r/base/rowsum.html) gives a row for each
state present only. A subject with no measurement of a biomarker has no
rows for it, so its states would be left out and the sums misaligned
with the states (an error, or a recycling warning); here they are zero
instead.

## Usage

``` r
rowsum_states(x, state, S)
```

## Arguments

- x:

  A numeric vector or matrix, one row per measurement.

- state:

  Each row's state (an integer in `1:S`).

- S:

  The number of states.

## Value

An `S`-row matrix.
