# Simulate future trajectories from the backward joint model

Draws `n_sim` complete futures for each patient from the fitted backward
joint model, conditional on the patient's longitudinal history up to
`prediction_time` and on being event-free at `prediction_time`: an event
time (and, with competing risks, an event type), and the values of every
biomarker at the requested `times`. Where
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
and
[`predictLongitudinal`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
summarize the predictive distribution, this returns samples from it, so
it can be used to generate synthetic patients or to propagate the
prediction into any other quantity (e.g. a patient's "digital twin"
under the fitted model).

Each draw follows the model's factorization \\f(T, D)\\ f(Y \mid T,
D)\\:

1.  \\(T, D)\\ is drawn from its posterior given the history,
    proportional to \\f(Y\_{hist} \mid T, D)\\ f(D \mid T)\\ f(T)\\
    restricted to \\T \> \\ `prediction_time`, evaluated on the same
    integration grid as
    [`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)'s
    denominator;

2.  the random effects \\b\\ are drawn from their Gaussian posterior
    given the history and the drawn \\(T, D)\\;

3.  the biomarkers at `times` are drawn from the longitudinal sub-model
    given \\(T, D, b)\\, adding residual error.

A patient with no non-missing biomarker measurement up to
`prediction_time` (e.g. a single baseline row with the biomarkers set to
`NA`) is simulated from the model's prior given their baseline
covariates, i.e. as a new synthetic patient.

## Usage

``` r
simulateTrajectory(
  fit,
  newdata,
  prediction_time,
  times,
  n_sim = 100,
  bandcount2 = 100,
  max_event_time = NULL,
  truncate = TRUE,
  future_covariates = NULL,
  seed = NULL,
  ...
)
```

## Arguments

- fit:

  A [`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  fit. For the two sub-models instead, see the section on them below.

- newdata:

  The patients' histories, in long format: a `data.frame` (or a list of
  them, one per longitudinal outcome) with the variables of the fit's
  formulas, one patient or many. Only the rows up to `prediction_time`
  are used; the event time and type can be left out, as for
  [`predict()`](https://wenhaoli18.github.io/BJM/reference/predict.fitBJM.md).

- prediction_time:

  Time used to make the prediction.

- times:

  Numeric vector of times (on the scale of `time_variable`) at which to
  simulate the biomarkers, each at least `prediction_time`.

- n_sim:

  Number of futures to draw per patient.

- bandcount2:

  The number of intervals the event-time distribution after
  `prediction_time` is discretized into (see Details and
  [`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)).

- max_event_time:

  Event times beyond this are reported as event-free through it, and the
  model is evaluated at it in their place (see Details). Defaults to
  `NULL`, the last follow-up time of the data
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  was fit on; `Inf` turns this off.

- truncate:

  If `TRUE`, biomarker values at or after the drawn event time are `NA`
  (see Details).

- future_covariates:

  Optional data frame of covariate values at future times: a
  `time_variable` column, one column per covariate to set, and
  optionally the patient id column (named as in `long_sub_random`) to
  set them per patient; without it, every row applies to every patient.
  It cannot set the biomarkers or the event time or type. See Details.

- seed:

  Optional integer seed, for reproducible draws. The caller's random
  number stream is left unchanged.

- ...:

  Only for a call with the sub-models; see the section on them.

## Value

A data frame of class `"simulateTrajectory.BJM"`, with one row per
patient, draw and element of `times`, and columns: the patient id (named
as in `long_sub_random`); `sim`, the draw number; `time_variable`;
`event_time`, the drawn event time, or `max_event_time` if the event
comes after it; `event`, 1 if the event occurs at `event_time` and 0 if
the patient is event-free through it; with competing risks, the drawn
event type (named as the response of `form_conditional_cr`, with the
same 0/1 coding, and `NA` when `event` is 0); and one column per
biomarker, named by its response variable (an ordered factor, with the
fitted categories as levels, for an ordinal biomarker). Attributes
`"prediction_time"`, `"times"` and `"max_event_time"` record the values
used, and `"history"` the continuous biomarker measurements conditioned
on (for
[`plot.simulateTrajectory.BJM`](https://wenhaoli18.github.io/BJM/reference/plot.simulateTrajectory.BJM.md)).

## Details

The event time is drawn on the grid of `bandcount2` intervals that
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
integrates over (each holding about the same share of the conditional
survival probability, with an extra edge at `max_event_time`): an
interval is drawn with its posterior probability, the model is evaluated
at the interval's mean event time under the survival sub-model, and the
event time reported is drawn from the survival sub-model within the
interval (one of the event times in it, within the follow-up of the data
it was fit on), so that summaries of the drawn event times (e.g. the
share before a given time) are not biased by rounding to a grid. The
grid ends with an open interval holding the rest of the survival
probability (see
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md));
an event time drawn there lies beyond the last edge, and is drawn from
the survival sub-model given that when `max_event_time` is later still.

Past the last follow-up time of the data
[`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
was fit on, the event-time distribution rests on an extrapolated
baseline hazard and the longitudinal sub-model's mean on event times it
was never fit on; drawn from a patient's prior (no history), a large
share of event times can land there, with implausible biomarker values.
So an event time beyond `max_event_time` (by default that last follow-up
time) is reported as event-free through `max_event_time` (`event = 0`,
`event_time = max_event_time`), and both the history's likelihood and
the simulated biomarkers use `T = max_event_time` in its place, i.e. a
patient whose event comes after follow-up is assumed to follow the
trajectory of one whose event comes at its end. `max_event_time = Inf`
turns this off and reproduces the event-time distribution
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
integrates over.

The biomarkers at `times` are evaluated with the covariates of the
patient's last row in `newdata` (with `time_variable` set to each
element of `times`), so a time-varying covariate is carried forward at
its last value, unless `future_covariates` says otherwise. Each row of
`future_covariates` sets the covariates in its columns from its
`time_variable` on, until a later row changes them: a time in `times`
takes the covariates of the last row at or before it, and those of the
patient's last row in `newdata` for anything that row does not set. The
history, and so the posterior of the event time and random effects, is
unaffected. A covariate that is a known function of time (such as
current age) is better written into the model formula as one (e.g.
`I(age + year)`), so that it is updated without `future_covariates`.
Comparing draws under different `future_covariates` compares the
outcomes the model associates with those covariate paths; it is not a
causal effect of changing them.

The backward model describes the biomarkers before the event. With
`truncate = TRUE` (the default) a value at a time at or after the drawn
(or censored) event time is `NA`; with `truncate = FALSE` it is still
drawn from the sub-model, which is the quantity whose density
[`predictLongitudinal`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
returns.

An ordinal biomarker (see
[`longitudinalSubCopula`](https://wenhaoli18.github.io/BJM/reference/longitudinalSubCopula.md))
is the discretization of a latent Gaussian score by the fitted
thresholds, and is simulated that way: its latent score is drawn like a
continuous biomarker (with unit residual variance) and cut into
categories. In the history it is known only to have fallen between the
thresholds bracketing its observed category: its contribution to the
likelihood of \\(T, D)\\ is a multivariate normal box probability,
computed as in
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
and the random effects are drawn by first drawing the history's latent
scores from their truncated multivariate normal distribution given the
continuous measurements (by rejection, or by Gibbs sampling when few
proposals fall in the box), and then the random effects given those
scores. Supply `seed` for reproducible draws.

## The two sub-models

The futures can also be drawn from the two sub-models, fitted with
[`survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
and
[`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
by the call of earlier versions, with the data first:
`simulateTrajectory(data_predict_all, long_fit_all, survival_fit_all, prediction_time, times, time_variable, survival_variable_all, survival_trans_function, n_sim, bandcount2, max_event_time, truncate, future_covariates, seed)`,
where `time_variable`, `survival_variable_all` and
`survival_trans_function` are as for
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md).

## See also

[`plot.simulateTrajectory.BJM`](https://wenhaoli18.github.io/BJM/reference/plot.simulateTrajectory.BJM.md)
to plot the draws.

## Examples

``` r
# \donttest{
data(pbc3)
fit <- fitBJM(pbc3[!duplicated(pbc3$id), ], pbc3, Surv(years, status3) ~ age + sex,
              long_sub_fixed = list(serBilir ~ year + age + sex + I(exp(-years / 5)) +
                                      I(year * exp(-years / 5)),
                                    albumin ~ year + age + sex + I(exp(-years / 5))),
              long_sub_random = list(~ year | id, ~ year | id), time_variable = "year")

# Patient 2's history up to year 3: 200 possible futures over years 3-8
history <- pbc3[pbc3$id == 2 & pbc3$year <= 3, ]
sims <- simulateTrajectory(fit, history, prediction_time = 3, times = seq(3, 8, by = 0.5),
                           n_sim = 200, seed = 1)
head(sims)
#>   id sim year event_time event  serBilir  albumin
#> 1  2   1  3.0   7.794875     1 0.5879254 3.301966
#> 2  2   1  3.5   7.794875     1 1.5931002 3.261701
#> 3  2   1  4.0   7.794875     1 1.3889765 3.211157
#> 4  2   1  4.5   7.794875     1 1.6180983 3.396329
#> 5  2   1  5.0   7.794875     1 1.5966660 3.116515
#> 6  2   1  5.5   7.794875     1 2.2104436 2.947054

# Covariates after the last row are carried forward unless
# future_covariates sets them from a given time on. Age at entry does not
# change, so this is only a sensitivity check of the forecast's dependence
# on age; a time-varying covariate such as ascites would be set the same
# way, e.g. data.frame(year = 6, ascites = "Yes").
older <- data.frame(year = 5, age = history$age[1] + 10)
sims_older <- simulateTrajectory(fit, history, prediction_time = 3, times = seq(3, 8, by = 0.5),
                                 n_sim = 200, seed = 1, future_covariates = older)
tapply(sims_older$serBilir - sims$serBilir, sims$year, mean, na.rm = TRUE)
#>         3       3.5         4       4.5         5       5.5         6       6.5 
#>  0.000000  0.000000  0.000000  0.000000 -0.130294 -0.130294 -0.130294 -0.130294 
#>         7       7.5         8 
#> -0.130294 -0.130294 -0.130294 

# Probability of an event within 2 years, from the draws
first <- sims[!duplicated(sims$sim), ]
mean(first$event == 1 & first$event_time <= 5)
#> [1] 0.025

# A new synthetic patient: baseline covariates only, biomarkers NA
new_patient <- data.frame(id = "new", year = 0, age = 50, sex = 1,
                          serBilir = NA, albumin = NA)
synthetic <- simulateTrajectory(fit, new_patient, prediction_time = 0, times = 0:6,
                                n_sim = 100, seed = 1)

plot(sims)

plot(sims, which = "event")

# }
```
