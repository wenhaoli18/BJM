# Cells of equal probability where the baseline is extrapolated

Helper for
[`censored_cells()`](https://wenhaoli18.github.io/BJM/reference/censored_cells.md):
`n_tail` cells of equal probability between `start` and `tau` under the
conditional survival `S_rel`, each at its midpoint. With `tau = Inf` the
cells end where `S_rel` falls below `tail_prob` times its value at
`start` (or at `far`), and the probability beyond goes to the last cell.

## Usage

``` r
extrapolated_cells(S_rel, start, tau, n_tail, tail_prob, far)
```

## Value

A list with each cell's time `t` and probability `p`, and `S_lower` and
`S_upper`, `S_rel` at its ends (0 at the end of a last cell that also
holds the probability beyond).
