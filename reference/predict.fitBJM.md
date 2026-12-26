# Dynamic prediction from a fitted backward joint model

The [`predict()`](https://rdrr.io/r/stats/predict.html) method for
[`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fits.
For each patient in `newdata` still event-free at `prediction_time`,
given their biomarker history up to that time:

- `type = "risk"`:

  the risk of the event in
  `(prediction_time, prediction_time + horizon]`, of each event type
  with competing risks;

- `type = "longitudinal"`:

  the predictive distribution of the biomarkers at
  `prediction_time + horizon`, given survival to then;

- `type = "event_time_distribution"`:

  the predictive distribution of the event time itself: its distribution
  function \\P(T \le s + h \mid Y, T \> s)\\ at one or more horizons
  \\h\\ (with competing risks also the cumulative incidence of each
  type), and its quantiles, e.g. the median time to the event and a
  prediction interval for it. Beyond the survival sub-model's last
  follow-up the distribution rests on its extrapolated baseline hazard,
  so upper quantiles that fall there are only as good as that tail (see
  [`survivalSubExternal`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md)).
  Right-censored fits only.

- `type = "recurrent_count"`:

  (experimental) for recurrent events, with the model fit to episodes as
  [`buildRecurrentEpisodes`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md)
  lays them out (event type 0 a recurrence, 1 a terminal event): the
  distribution of the *number* of recurrences in the window, and the
  probability of a terminal event in it, by simulating each patient
  forward, episode by episode. `newdata` then holds each patient's open
  episode, and `prediction_time` is on the episode clock (`0` at the
  episode's start).

The fit supplies the two sub-models, the visit-time variable and the
event-time transformations, so they need not be passed again. A fit with
a frailty (recurrent events) first goes through
[`updateFrailty`](https://wenhaoli18.github.io/BJM/reference/updateFrailty.md)
with the earlier episodes of the patients in `newdata`. The predictions
are made by
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
[`predictLongitudinal`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md),
[`predictEventTime`](https://wenhaoli18.github.io/BJM/reference/predictEventTime.md)
and
[`predictRecurrentCount`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md),
which take the sub-models directly and whose pages give every option and
the details of the computation.

## Usage

``` r
# S3 method for class 'fitBJM'
predict(
  object,
  newdata,
  prediction_time,
  horizon,
  type = c("risk", "longitudinal", "event_time_distribution", "recurrent_count"),
  ...
)
```

## Arguments

- object:

  A [`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  fit.

- newdata:

  The patients' longitudinal history, long format: one data frame (used
  for every biomarker) or a list with one per biomarker, as
  `data_predict_all` in
  [`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md).
  Rows after `prediction_time` are left out, with a warning. The
  event-time column, unknown for a patient being predicted, can be left
  out (or `NA`); a patient whose recorded event time is before
  `prediction_time` is not predicted. With `type = "recurrent_count"`,
  the rows of each patient's open episode only (for example the
  `long_data` rows of
  [`buildRecurrentEpisodes()`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md)
  for the patient's last episode); the patient's last row supplies the
  covariates of the later episodes.

- prediction_time:

  The time at which the prediction is made.

- horizon:

  Length of the window after `prediction_time`; with
  `type = "event_time_distribution"`, one or more such lengths.

- type:

  What to predict; see Description.

- ...:

  Options of the prediction:

  `bandcount1`, `bandcount2`

  :   (`"risk"`; `bandcount2` also `"longitudinal"`) grid points of the
      numerical integration over the event time, within and beyond the
      window. The default, `"auto"`, doubles them until the result is
      stable, with a warning if it is not; fixed numbers are faster
      ([`checkBandcountConvergence`](https://wenhaoli18.github.io/BJM/reference/checkBandcountConvergence.md)
      helps choose them). With `"recurrent_count"`, `bandcount2` is the
      event-time grid of each simulated episode, 100 points by default.

  `bio_i`

  :   (`"longitudinal"`) which biomarkers, by position; `NULL`, the
      default, for all.

  `bandcount3`

  :   (`"longitudinal"`) points of the grid of biomarker values for the
      predicted density; `"auto"` by default.

  `probs`

  :   (`"event_time_distribution"`) probabilities of the quantiles;
      `c(0.1, 0.5, 0.9)` by default.

  `n_grid`, `n_tail`

  :   (`"event_time_distribution"`) grid cells of the event time up to
      the last horizon or the last follow-up (200), and beyond it (100).

  `stay_lengths`

  :   (`"recurrent_count"`) the times from a recurrence to the start of
      the next episode (a discharge, say), resampled with replacement;
      `0`, the default, for none. Or a `function(row, k, n)` that draws
      them (see
      [`predictRecurrentCount`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)).

  `n_sim`, `max_stages`

  :   (`"recurrent_count"`) paths simulated per patient (200), and most
      episodes per path (10; a warning tells when paths are still
      running at it).

  `next_covariates`, `episode_variable`

  :   (`"recurrent_count"`) the covariates of the later episodes: by
      default the episode counter, `"episode"`, goes up by one per
      episode, up to its largest value in the data the model was fit on.

  `seed`

  :   (`"recurrent_count"`) an optional seed, leaving the caller's
      random number stream unchanged.

  `n_cores`

  :   CPU cores, used with an ordinal biomarker.

## Value

For `"risk"`, a `"predictRisk.BJM"` object: `risk_prob_1`, and with
competing risks `risk_prob_2` (the risks of event types 0 and 1), named
by patient id. For `"longitudinal"`, a `"predictLongitudinal.BJM"`
object (a list of them for several biomarkers), which
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws; see
[`predictLongitudinal`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
for its elements. For `"event_time_distribution"`, a
`"predictEventTime.BJM"` object: `cdf` (patients x horizons), with
competing risks `cif` (one such matrix per event type, summing to
`cdf`), and `quantile` (patients x `probs`, in absolute time). For
`"recurrent_count"`, a `"predictRecurrentCount.BJM"` object: `summary`,
one row per patient with the expected number of recurrences in the
window (`mean_count`), the probabilities of 0, 1, 2 and 3 or more, and
that of a terminal event (`p_death`); and the simulated paths (`counts`,
`died`); see
[`predictRecurrentCount`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md).

## Examples

``` r
# \donttest{
data(pbc3)
pbc3_surv <- pbc3[!duplicated(pbc3$id), ]
fit <- fitBJM(pbc3_surv, pbc3, Surv(years, status3) ~ age + sex,
              long_sub_fixed = list(serBilir ~ year + age + sex + I(exp(-years / 5)) +
                                      year:I(exp(-years / 5)),
                                    albumin ~ year + age + sex + I(exp(-years / 5))),
              long_sub_random = list(~ year | id, ~ year | id), time_variable = "year",
              form_conditional_cr = status4 ~ years + age + sex)

# two patients' visits up to year 3; their event times are not known yet
history <- pbc3[pbc3$id %in% c(2, 7) & pbc3$year <= 3, c("id", "year", "age", "sex",
                                                         "serBilir", "albumin")]
predict(fit, newdata = history, prediction_time = 3, horizon = 3)
#> 
#> =================================================================
#>  Dynamic Prediction - Event Risk
#> -----------------------------------------------------------------
#>   Competing risks   : Yes
#>   Subjects          : 2
#> -----------------------------------------------------------------
#> 
#>  Subject Cause 1 Risk Cause 2 Risk Total Risk
#>        2       0.0860       0.0039     0.0898
#>        7       0.0146       0.0008     0.0154
#> 
#> =================================================================
#> 
predict(fit, newdata = history, prediction_time = 3, horizon = 3, type = "longitudinal",
        bio_i = 1)
#> 
#> =================================================================
#>  Dynamic Prediction - Future Biomarker
#> -----------------------------------------------------------------
#>   Y grid range      : [-3.458, 4.925]  (201 points)
#>   Subjects          : 2
#> -----------------------------------------------------------------
#> 
#>  Subject MAP(Biomarker) Post.Mean Post.SD    2.5%  97.5%
#>        2         0.9136    0.9236  0.6865 -0.3980 2.2847
#>        7         0.3186    0.3250  0.6524 -0.9429 1.6140
#> 
#>   MAP = mode of the predictive density (Maximum A Posteriori)
#>   Posterior summaries from density grid of 201 points.
#> 
#> =================================================================
#> 
predict(fit, newdata = history, prediction_time = 3, horizon = c(1, 3, 5),
        type = "event_time_distribution")
#> Predictive distribution of the event time at prediction_time = 3
#> 
#> P(T <= prediction_time + h | history, T > prediction_time):
#>        h1     h3     h5
#> 2 0.01350 0.0898 0.2360
#> 7 0.00109 0.0154 0.0724
#> 
#> Quantiles of T (absolute times):
#>    10%  50%  90%
#> 2 6.18 10.7 28.9
#> 7 8.47 16.3 33.4
# }
```
