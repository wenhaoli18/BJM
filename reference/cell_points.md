# Points the cells of an event-time grid are evaluated at

Each cell's midpoint, and for the open cell beyond the end of the grid
(an upper edge of `Inf`, see
[`prepare_infinity_grid()`](https://wenhaoli18.github.io/BJM/reference/prepare_infinity_grid.md))
its lower edge.

## Usage

``` r
cell_points(edges, lower = edges[-length(edges)], upper = edges[-1])
```

## Arguments

- edges:

  Increasing cell edges, the last possibly `Inf`.

- lower, upper:

  Alternatively, the cells' lower and upper edges.

## Value

One point per cell.
