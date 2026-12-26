# Risk under a longitudinal sub-model that shares the frailty

The
[`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
computation for a longitudinal sub-model fit with
`longitudinalSub(frailty = )`: the posterior of the event time (and
type) integrates over the patient's frailty jointly with the biomarkers,
on the window grid (`edges_window`) and the grid beyond it
(`edges_tail`), whose cells are evaluated at `points` (those of
[`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)).

## Usage

``` r
linked_risk(
  data_predict_all,
  long_fit_all,
  survival_fit_all,
  edges_window,
  edges_tail,
  survival_variable,
  time_variable,
  survival_variable_all,
  survival_trans_function,
  points
)
```

## Value

A list with `risk_prob_1` and `risk_prob_2` (`NULL` without competing
risks), named by patient.
