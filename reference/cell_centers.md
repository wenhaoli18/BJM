# Event times the cells of an event-time grid are evaluated at

The integrals over the event time weight the sub-models, evaluated at
one event time per cell, by the survival sub-model's probability of the
cell. That time is the cell's mean event time under the survival
sub-model: the at-risk patients' distributions given survival to the
grid's first edge, averaged over the patients (the EM places its cells
the same way, see
[`censored_cells()`](https://wenhaoli18.github.io/BJM/reference/censored_cells.md)).
Within the follow-up the Breslow baseline is a step function, so all of
a cell's probability sits at the event times in it, and a cell holding
one event time is evaluated exactly there. The midpoints used before
([`cell_points()`](https://wenhaoli18.github.io/BJM/reference/cell_points.md))
could lie far from them: the cell holding the last event time also
spanned the stretch without events from it to the last follow-up time,
and as its edges are set by probability (see
[`equal_mass_edges()`](https://wenhaoli18.github.io/BJM/reference/equal_mass_edges.md))
it did not get narrower as the grid was refined, so the integrals did
not converge. In `pbc3` a risk was off by up to 0.3\\ taken as censored.
A cell without probability keeps its midpoint, and the open cell beyond
the grid (an upper edge of `Inf`) its lower edge.

## Usage

``` r
cell_centers(
  data_predict_all,
  long_fit_all,
  survival_fit_all,
  edges,
  setup = NULL,
  n_fine = 1000
)
```

## Arguments

- data_predict_all, long_fit_all, survival_fit_all:

  The patients and sub-models, as for
  [`conditional_survival_setup()`](https://wenhaoli18.github.io/BJM/reference/conditional_survival_setup.md).

- edges:

  Increasing cell edges, the last possibly `Inf`.

- setup:

  Optional:
  [`conditional_survival_setup()`](https://wenhaoli18.github.io/BJM/reference/conditional_survival_setup.md)
  for them, if already computed.

- n_fine:

  Points of the fine grid beyond the baseline table, where the
  extrapolated baseline spreads the probability out.

## Value

One event time per cell.
