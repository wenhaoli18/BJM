# Plot calibration of dynamic risk predictions

Checks whether the predicted risks are numerically right, not just well
ranked. At each landmark `s` in `prediction_time`, every subject in
`newdata` still event-free at `s` gets a predicted risk from
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
of an event in `(s, s + horizon]`, using only their longitudinal history
up to `s`. The subjects are split into `n_groups` groups of about equal
size by predicted risk, and for each group the mean predicted risk
(horizontal axis) is plotted against the observed risk (vertical axis):
one minus the Kaplan–Meier estimate at `s + horizon` or, with competing
risks, the Aalen–Johansen cumulative incidence of that event type, both
of which account for censoring, with 95% confidence intervals. Points on
the diagonal mean the predictions are well calibrated; points below it
mean the model overestimates the risk, above it that it underestimates
it.

Evaluating on the data the sub-models were fit on gives an optimistic
(apparent) calibration; pass held-out validation data in `newdata` when
available.

For an **interval-censored** fit (experimental), the observed risk of a
group is a nonparametric (Turnbull-type) estimate from the subjects'
intervals, left-truncated at each subject's last visit up to the
landmark – with competing risks, the cumulative incidence estimate of
Hudgens, Satten and Longini (2001) – so it estimates the same quantity
[`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
predicts, without using the model. Within an interval the timing of the
event is not identified, so the estimate is less precise than with exact
times, and no confidence interval is drawn. In simulations it was
unbiased when the visits were at most about `horizon` apart, but with
visits further apart than `horizon` the window mostly falls inside the
subjects' intervals and the observed risk of the higher-risk groups was
much too high (up to +0.27 with visits every 2–6 years and a 2-year
window). An observed risk computed from the model's own posterior was
more precise, but followed the predictions of a deliberately
miscalibrated model instead of the truth, so it is not offered.

## Usage

``` r
calibrationPlot(
  fit,
  newdata,
  prediction_time,
  horizon,
  n_groups = 10,
  bandcount1 = "auto",
  bandcount2 = "auto",
  ...
)
```

## Arguments

- fit:

  A [`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  fit. For the two sub-models instead, see the section on them below.

- newdata:

  The evaluation data, in long format: a `data.frame` (or a list of
  them, one per longitudinal outcome) with the variables of the fit's
  formulas and each subject's observed outcome: the survival time and
  status variables of the survival sub-model's Cox formula and, with
  competing risks, the event type variable of its `form_conditional_cr`.
  The outcome is taken from the first data frame and is hidden from the
  predictions.

- prediction_time:

  A vector of landmark times.

- horizon:

  The prediction horizon (a single positive number): the window after
  each landmark in which events are counted.

- n_groups:

  Number of risk groups per landmark. Default `10` (deciles); fewer
  groups give more stable observed risks in small data.

- bandcount1, bandcount2:

  As for
  [`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md);
  passed to it at each landmark. `"auto"` (the default) re-tunes them in
  every call, which over a whole cohort is several times slower than
  fixed values (about 10 times for 160 patients in `pbc3`): for a large
  evaluation, choose them once on a few patients with
  [`checkBandcountConvergence`](https://wenhaoli18.github.io/BJM/reference/checkBandcountConvergence.md)
  and pass the numbers.

- ...:

  Only for a call with the sub-models; see the section on them.

## Value

A `ggplot` object with one panel per landmark (and, with competing
risks, per event type). Its `data` element is a `data.frame` with one
row per risk group, and columns `landmark`, `cause`, `group`,
`predicted`, `observed`, `lower`, `upper`, `n` (subjects in the group)
and `n_cases` (events of that type observed in the window).

## The two sub-models

The plot can also be drawn from the two sub-models, fitted with
[`survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
and
[`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
by the call of earlier versions, with the data first:
`calibrationPlot(data_predict_all, long_fit_all, survival_fit_all, prediction_time, horizon, time_variable, survival_variable_all, survival_trans_function, n_groups, bandcount1, bandcount2)`,
where `time_variable`, `survival_variable_all` and
`survival_trans_function` are as for
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md).

## Examples

``` r
# \donttest{
data(pbc3)
fit <- fitBJM(pbc3[!duplicated(pbc3$id), ], pbc3, Surv(years, status3) ~ age + sex,
              long_sub_fixed = serBilir ~ year + age + sex + I(exp(-years / 5)) +
                I(year * exp(-years / 5)),
              long_sub_random = ~ year | id, time_variable = "year")

# apparent calibration on the fitting data: 3-year landmark, 2-year window
calibrationPlot(fit, pbc3, prediction_time = 3, horizon = 2, n_groups = 5)

# }
```
