# Plot risk and future biomarker predictions across a horizon sweep

Fixes the landmark time at `prediction_time` and sweeps forward over a
range of prediction horizons, calling
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
(and, when `bio_pred` is supplied,
[`predictLongitudinal`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md))
at each horizon to trace out how predicted event risk (and, optionally,
the predicted density/point-forecast of biomarker `bio_pred`) evolves
the further out the prediction window extends from a single fixed
landmark. This contrasts with
[`riskPlot`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md),
which instead fixes the horizon and sweeps over a set of landmark times.

## Usage

``` r
predictPlot(
  data_predict_all_one,
  long_fit_all,
  survival_fit_all,
  prediction_time = 4,
  horizon = seq(0, 3, 0.5),
  time_variable,
  survival_variable_all,
  survival_trans_function,
  bandcount1 = "auto",
  bandcount2 = "auto",
  bandcount3 = "auto",
  bio_his = 1,
  bio_pred = 1,
  density = 1,
  n_cores = 1
)
```

## Arguments

- data_predict_all_one:

  This involves a collection of `data.frame` one object for dynamic
  prediction and making plots, each corresponding to a distinct
  longitudinal outcome. These data frames should contain the variables
  specified in `long_sub_fixed` and `long_sub_random`. Utilizing a list
  structure allows for the incorporation of multiple longitudinal
  outcomes, each potentially following different measurement protocols.
  In instances where all longitudinal outcomes are recorded at identical
  time points across patients, a singular `data.frame` object may be
  used in a `list`. Alternatively, a single bare `data.frame` (not
  wrapped in a list) may be supplied directly; it is then reused for
  every longitudinal outcome. It is presumed that each data frame is
  structured in a long format. Only the visits up to `prediction_time`
  are used. With a
  [`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fit,
  the patient's event time (and event type) can be left out, as for
  [`predict()`](https://wenhaoli18.github.io/BJM/reference/predict.fitBJM.md).

- long_fit_all:

  A `longitudinalSub.BJM` object from
  [`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
  or a [`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  fit. A fit also supplies `survival_fit_all`, `time_variable`,
  `survival_variable_all` and `survival_trans_function`: leave them out
  and name the arguments that follow, e.g.
  `predictPlot(history, fit, prediction_time = 5, horizon = 1:3)`.
  (`time_variable` and the event-time transformations may still be
  given, if they agree with the fit's.)

- survival_fit_all:

  A `survivalSub.BJM` object from
  [`survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md);
  left out with a `fitBJM` fit.

- prediction_time:

  Time used to make the prediction.

- horizon:

  Prediction horizon.

- time_variable:

  The name of time variable in linear mixed model; taken from a `fitBJM`
  fit.

- survival_variable_all:

  The name of the transformed time-to-event outcomes variable; taken
  from a `fitBJM` fit.

- survival_trans_function:

  The transformation function used for time-to-event outcomes, in the
  order of `survival_variable_all`; taken from a `fitBJM` fit.

- bandcount1:

  The number of grid points spanning the prediction window, from
  `prediction_time` to `prediction_time + horizon`. Larger values give a
  more accurate but slower estimate. Defaults to `"auto"`, which
  resolves it once, before looping over `horizon` (using the largest
  requested horizon as a representative probe), by doubling from a
  built-in starting value until the predicted risk stabilizes; see
  [`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)'s
  `bandcount1` for details of that search. The resolved value is then
  reused, fixed, for every point in `horizon` – it is not re-searched on
  every iteration.

- bandcount2:

  The number of grid points used to approximate integrating out to
  infinity when normalizing the predicted risk/density. A wider
  follow-up range needs a larger `bandcount2` to keep the grid spacing
  comparable. Defaults to `"auto"`; resolved the same way as
  `bandcount1` (jointly with it, when both are `"auto"`).

- bandcount3:

  The number of points in the candidate-biomarker-value grid used to
  build the predicted density curve; controls the resolution of the
  density, not a time integral. Defaults to `"auto"`; resolved the same
  way, but only when `bio_pred` is non-`NULL` (it is unused otherwise).

  Pass explicit numbers instead of `"auto"` for full manual control, or
  use
  [`checkBandcountConvergence()`](https://wenhaoli18.github.io/BJM/reference/checkBandcountConvergence.md)
  (applied to
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)/
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  directly) to inspect the convergence behavior yourself. See also
  [`vignette("BJM-intro", package = "BJM")`](https://wenhaoli18.github.io/BJM/articles/BJM-intro.md)
  for further guidance on choosing `bandcount1`/`bandcount2`/
  `bandcount3`.

- bio_his:

  Which biomarker history will be plotted

- bio_pred:

  Indicator, predict future biomarker or not, if NULL do not predict

- density:

  Indicator, plot future biomarker density or not, if NULL do not plot.
  For an ordinal biomarker the prediction is instead drawn as each
  category's predicted probability (points sized by it), with the axis
  labelled by category.

- n_cores:

  Number of CPU cores to use for computing the prediction at each point
  in `horizon`. Each point is computed independently, so this loop can
  be dispatched across cores. Defaults to `1` (serial execution;
  identical behavior/output to versions of this function without this
  argument). Values greater than `1` use
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html),
  which relies on forking and is therefore only actually parallel on
  Unix-like systems (Linux, macOS); on Windows, `mclapply()` silently
  runs the iterations serially regardless of `n_cores` (a limitation of
  R's fork-based parallelism, not of this package). Parallel execution
  produces exactly the same numeric result as serial execution – only
  the order in which iterations are computed (not the order results are
  assembled in) changes.

## Value

Plot of risk and future biomarker with density using dynamic prediction.

## Examples

``` r
# \donttest{
data(pbc3)
fit <- fitBJM(pbc3[!duplicated(pbc3$id), ], pbc3, Surv(years, status3) ~ age + sex,
              long_sub_fixed = list(serBilir ~ year + age + sex + I(exp(-years / 5)) +
                                      I(year * exp(-years / 5)),
                                    albumin ~ year + age + sex + I(exp(-years / 5))),
              long_sub_random = list(~ year | id, ~ year | id), time_variable = "year")

# patient 2's serum bilirubin up to year 5, its predicted values and the
# risk of an event 0.5, 1, ..., 3 years later
patient <- pbc3[pbc3$id == 2, ]
predictPlot(patient, fit, prediction_time = 5, horizon = seq(0.5, 3, 0.5),
            bio_his = 1, bio_pred = 1, bandcount1 = 10, bandcount2 = 10, bandcount3 = 200)

# }
```
