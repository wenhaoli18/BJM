# Joint posterior of the event time and the frailty on a grid

Shared by
[`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
and
[`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
for a longitudinal sub-model that shares the survival sub-model's
frailty: for each patient, the unnormalized posterior mass of each
event-time interval \\(e\_{k-1}, e_k\]\\, log frailty node \\c_q\\ and
event type \\d\\, \$\$\pi(c_q) \exp(\ell_d(T_k, c_q)) P(D = d \mid T_k)
\[\exp(-z_q H\_{k-1}) - \exp(-z_q H_k)\],\$\$ with \\z_q = e^{c_q}\\,
\\\pi\\ the frailty distribution given the earlier episodes and \\H\\
the cumulative hazards at \\Z = 1\\. Everything but the sum is set up
here: the integrand's per-patient log shift (its largest value over all
cells), so that it never overflows.

## Usage

``` r
linked_setup(
  data_predict_all,
  data_long,
  long_fit_all,
  survival_fit_all,
  lower,
  upper,
  prediction_time,
  survival_variable,
  time_variable,
  survival_variable_all,
  survival_trans_function,
  points = NULL
)

linked_log_integrand(setup, q, j)

linked_interval_prob(setup, q)

linked_masses(setup)
```

## Arguments

- data_predict_all:

  Prediction data with every patient's covariates in its first data
  frame (the survival part).

- data_long:

  Their biomarker measurements (complete rows).

- lower, upper:

  The intervals' edges, tiling the grid (each lower edge the previous
  upper one); an upper edge of `Inf` is the open cell beyond the grid
  (see
  [`prepare_infinity_grid()`](https://wenhaoli18.github.io/BJM/reference/prepare_infinity_grid.md)).

- prediction_time:

  The time the patients are known to be event-free to.

- points:

  The event times the intervals are evaluated at; by default their mean
  event times (see
  [`cell_centers()`](https://wenhaoli18.github.io/BJM/reference/cell_centers.md)),
  and for the open cell its lower edge.

- setup:

  Output of `linked_setup()`.

- q, j:

  A node and an event type.

## Value

A list with the pieces, one column per patient of
`data_predict_all[[1]]`.

## Functions

- `linked_log_integrand()`: The log integrand without the interval
  probability, at node `q` and event type `j`: a `K x n` matrix.

- `linked_interval_prob()`: Probability of each interval given the
  frailty at node `q`: a `K x n` matrix.

- `linked_masses()`: The posterior mass of each interval and event type,
  summed over the frailty: a list of `K x n` matrices, one per event
  type, scaled by the patient's shift.
