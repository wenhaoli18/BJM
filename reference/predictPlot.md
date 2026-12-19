# Plot risk and future biomarker predictions across a horizon sweep

Fixes the landmark time at `prediction_time` and sweeps forward over a
range of prediction horizons, calling
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
(and, with `prediction = TRUE`,
[`predictLongitudinal`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md))
at each horizon to trace out how predicted event risk (and, optionally,
the predicted density/point-forecast of biomarker `bio_i`) evolves the
further out the prediction window extends from a single fixed landmark.
This contrasts with
[`riskPlot`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md),
which instead fixes the horizon and sweeps over a set of landmark times.

## Usage

``` r
predictPlot(
  fit,
  newdata,
  prediction_time,
  horizon = seq(0, 3, 0.5),
  bio_i = 1,
  prediction = TRUE,
  density = TRUE,
  bandcount1 = "auto",
  bandcount2 = "auto",
  bandcount3 = "auto",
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
  formulas. Only the visits up to `prediction_time` are used; the event
  time (and event type) can be left out, as for
  [`predict()`](https://wenhaoli18.github.io/BJM/reference/predict.fitBJM.md).

- prediction_time:

  Time used to make the prediction.

- horizon:

  Prediction horizon.

- bio_i:

  The biomarker drawn (by position in the fit's `long_sub_fixed`): its
  history and, with `prediction = TRUE`, its predicted future values.
  Default `1`.

- prediction:

  Logical: also predict the biomarker's future values. Default `TRUE`;
  `FALSE` draws the history and the risks only.

- density:

  Logical: draw the predicted density of the biomarker around its
  predicted values. Default `TRUE`. For an ordinal biomarker the
  prediction is instead drawn as each category's predicted probability
  (points sized by it), with the axis labelled by category.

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
  way, but only when `prediction = TRUE` (it is unused otherwise).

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

- ...:

  Only for a call with the sub-models; see the section on them.

## Value

Plot of risk and future biomarker with density using dynamic prediction.

## The two sub-models

The plot can also be drawn from the two sub-models, fitted with
[`survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
and
[`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
by the call of earlier versions, with the data first:
`predictPlot(data_predict_all_one, long_fit_all, survival_fit_all, prediction_time, horizon, time_variable, survival_variable_all, survival_trans_function, bandcount1, bandcount2, bandcount3, bio_his, bio_pred, density, n_cores)`.
There `bio_his` is the biomarker drawn, `bio_pred` and `density` are
`NULL` to leave out the prediction and the density (any other value
keeps them), and `time_variable`, `survival_variable_all` and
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

# patient 2's serum bilirubin up to year 5, its predicted values and the
# risk of an event 0.5, 1, ..., 3 years later
patient <- pbc3[pbc3$id == 2, ]
predictPlot(fit, patient, prediction_time = 5, horizon = seq(0.5, 3, 0.5),
            bio_i = 1, bandcount1 = 10, bandcount2 = 10, bandcount3 = 200)

# }
```
