# Plot predicted risk across a sweep of landmark times

Fixes the prediction horizon and sweeps backward/forward over a set of
landmark times, calling
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
at each landmark in `prediction_time` to trace out how predicted event
risk over that fixed-length window changes as the landmark moves – i.e.
as more (or less) of the subject's longitudinal history is used to
update their risk. `prediction_time` may be a vector of landmark times
to use directly; a single value, which is expanded to three landmarks
(`prediction_time`, `1.5 * prediction_time`, `2 * prediction_time`); or
`NULL`, which uses every observed longitudinal measurement time (across
subjects, from the first biomarker's data) as a landmark. This contrasts
with
[`predictPlot`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md),
which instead fixes the landmark and sweeps over a range of horizons.
The optional `bio_i` argument only selects which biomarker's observed
trajectory is overlaid on the plot for visual reference – it does not
affect the risk computation itself (unlike
[`predictPlot`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)'s
`prediction`, which drives a biomarker density prediction).

When the data give the subject's survival time and status, a vertical
line marks the end of follow-up: solid for an observed event (coloured
by event type with competing risks), dashed grey for a censoring.

## Usage

``` r
riskPlot(
  fit,
  newdata,
  prediction_time = NULL,
  horizon,
  bio_i = NULL,
  bandcount1 = "auto",
  bandcount2 = "auto",
  n_cores = 1,
  ...
)
```

## Arguments

- fit:

  A [`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  fit. For the two sub-models instead, see the section on them below.

- newdata:

  The patient's data, in long format: a `data.frame` (or a list of them,
  one per longitudinal outcome) with the variables of the fit's
  formulas. The event time (and event type) can be left out, as for
  [`predict()`](https://wenhaoli18.github.io/BJM/reference/predict.fitBJM.md);
  given, they mark the end of follow-up on the plot.

- prediction_time:

  The landmark time(s) at which risks are predicted and plotted: `NULL`
  (the default) uses every visit time (`time_variable`) in the patient's
  data; a single value `s` uses the three landmarks `s`, `1.5 * s` and
  `2 * s`; a vector uses those times. At each landmark only the history
  up to it is used.

- horizon:

  Prediction horizon.

- bio_i:

  Biomarker whose observed history is drawn alongside the predicted
  risks (by position in the fit's `long_sub_fixed`); `NULL` (the
  default) draws the predicted risks only.

- bandcount1:

  The number of grid points spanning the prediction window, from
  `prediction_time` to `prediction_time + horizon`. Larger values give a
  more accurate but slower estimate. Defaults to `"auto"`, which
  resolves it once, before looping over the landmark times, (using the
  first landmark time as a representative probe) by doubling from a
  built-in starting value until the predicted risk stabilizes; see
  [`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)'s
  `bandcount1` for details of that search. The resolved value is then
  reused, fixed, for every landmark time – it is not re-searched on
  every iteration.

- bandcount2:

  The number of grid points used to approximate integrating out to
  infinity when normalizing the predicted risk. A wider follow-up range
  needs a larger `bandcount2` to keep the grid spacing comparable.
  Defaults to `"auto"`; resolved the same way as `bandcount1` (jointly
  with it, when both are `"auto"`).

  Pass explicit numbers instead of `"auto"` for full manual control, or
  use
  [`checkBandcountConvergence()`](https://wenhaoli18.github.io/BJM/reference/checkBandcountConvergence.md)
  (applied to
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  directly) to inspect the convergence behavior yourself. See also
  [`vignette("BJM-intro", package = "BJM")`](https://wenhaoli18.github.io/BJM/articles/BJM-intro.md)
  for further guidance on choosing `bandcount1`/`bandcount2`.

- n_cores:

  Number of CPU cores to use for computing the prediction at each
  landmark time in `prediction_time`. Each landmark time is computed
  independently, so this loop can be dispatched across cores. Defaults
  to `1` (serial execution; identical behavior/output to versions of
  this function without this argument). Values greater than `1` use
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html),
  which relies on forking and is therefore only actually parallel on
  Unix-like systems (Linux, macOS); on Windows, `mclapply()` silently
  runs the iterations serially regardless of `n_cores` (a limitation of
  R's fork-based parallelism, not of this package). Parallel execution
  produces exactly the same numeric result as serial execution – only
  the order in which iterations are computed (not the order results are
  assembled in) changes.

- ...:

  Only for a call with the sub-models; see the section on them.

## Value

Plot of risk using dynamic prediction.

## The two sub-models

The plot can also be drawn from the two sub-models, fitted with
[`survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
and
[`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
by the call of earlier versions, with the data first:
`riskPlot(data_predict_all_pre, long_fit_all, survival_fit_all, prediction_time, bio_i, horizon, time_variable, survival_variable_all, survival_trans_function, bandcount1, bandcount2, n_cores)`,
where `time_variable`, `survival_variable_all` and
`survival_trans_function` are as for
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md).

## Examples

``` r
# \donttest{
data(pbc3)
fit <- fitBJM(pbc3[!duplicated(pbc3$id), ], pbc3, Surv(years, status3) ~ age + sex,
              long_sub_fixed = list(serBilir ~ year + age + sex + I(exp(-years / 5)) +
                                      I(year * exp(-years / 5)),
                                    albumin ~ year + age + sex + I(exp(-years / 5))),
              long_sub_random = list(~ year | id, ~ year | id), time_variable = "year")

# one patient's whole history; risks within 2 years of landmarks 2, 3, 4
patient <- pbc3[pbc3$id == 2, ]
riskPlot(fit, patient, prediction_time = c(2, 3, 4), horizon = 2, bio_i = 1,
         bandcount1 = 10, bandcount2 = 20)


# the same from the two sub-models, with the settings spelled out
riskPlot(patient, fit$long_fit_all, fit$survival_fit_all, prediction_time = c(2, 3, 4),
         bio_i = 1, horizon = 2, time_variable = "year",
         survival_variable_all = NULL, survival_trans_function = NULL,
         bandcount1 = 10, bandcount2 = 20)

# }
```
