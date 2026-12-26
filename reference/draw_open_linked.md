# Draw the open episode's event time, type and the frailty jointly

Stage 1 of
[`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
for a longitudinal sub-model that shares the frailty: `n_sim` draws per
patient of the open episode's event time and type and the patient's
frailty, from their joint posterior given the earlier episodes and the
open episode's biomarkers (see
[`linked_setup()`](https://wenhaoli18.github.io/BJM/reference/linked_setup.md)),
on the event-time grid
[`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
uses (event time from the survival sub-model given the frailty, within
its interval, see
[`draw_within_cells()`](https://wenhaoli18.github.io/BJM/reference/draw_within_cells.md),
or for the open cell beyond the grid, beyond it, see
[`draw_beyond_grid()`](https://wenhaoli18.github.io/BJM/reference/draw_beyond_grid.md)).
The later episodes are then drawn given that frailty.

## Usage

``` r
draw_open_linked(
  data_predict,
  long_fit_all,
  survival_fit_all,
  prediction_time,
  time_variable,
  survival_variable_all,
  survival_trans_function,
  n_sim,
  bandcount2,
  pids
)
```

## Arguments

- pids:

  The patients, in the order of the returned rows.

## Value

A list of `length(pids) x n_sim` matrices: `event_time` (on the episode
clock), `type` (0, or 1 for the event type coded

1.  and `Z`; `NA` rows for a patient not at risk.
