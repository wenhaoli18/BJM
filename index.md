# BJM

BJM fits a *backward joint model* of multivariate longitudinal outcomes
and time-to-event data, and uses it to make **dynamic predictions**:
given a patient’s longitudinal history up to some `prediction_time`,
predict their risk of an event (and, if desired, their future biomarker
values) conditional on survival to that point. The backward joint model
formulation keeps fitting and prediction fast, even with large sample
sizes and many longitudinal variables, and accommodates irregularly
measured longitudinal data and competing risks.

## Installation

``` r

install.packages("BJM")
```

[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md), used
in the quick start below, is new in BJM 0.3.2. If
`packageVersion("BJM")` is older, install the development version from
GitHub:

``` r

# install.packages("remotes")
remotes::install_github("wenhaoli18/BJM")
```

or from a local clone or tarball with
`devtools::install_local("path/to/BJM")`.

## Quick start

[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fits
the model and [`predict()`](https://rdrr.io/r/stats/predict.html) makes
dynamic predictions with it.

``` r

library(BJM)
data(pbc3)

## 1. Fit the model: the survival sub-model (death, with transplantation
##    competing) and a mixed model per biomarker, fit to every patient,
##    the censored included
pbc3_surv <- pbc3[!duplicated(pbc3$id), ]   # one row per patient

fit <- fitBJM(
  data_survival = pbc3_surv,
  data_fit_all = pbc3,                       # long format, every patient
  form_marginal_surv = Surv(years, status3) ~ age + sex,
  form_conditional_cr = status4 ~ years + age + sex,
  long_sub_fixed = list(                     # event time through exp(-years / 5)
    serBilir = serBilir ~ age + sex + year * I(exp(-years / 5)),
    albumin  = albumin  ~ age + sex + year * I(exp(-years / 5))
  ),
  long_sub_random = list(serBilir = ~ year | id, albumin = ~ year | id),
  time_variable = "year"
)
fit

## 2. Predict for a patient from their visits up to prediction_time
history <- pbc3[pbc3$id == 2 & pbc3$year <= 5, ]

# risk of each event type within 1 year of year 5
predict(fit, newdata = history, prediction_time = 5, horizon = 1)

# serum bilirubin 1 year later, given survival to then
bio <- predict(fit, newdata = history, prediction_time = 5, horizon = 1,
               type = "longitudinal", bio_i = 1)
bio$Y_predict

## 3. Plot their serum bilirubin and risks within 2 years of landmarks 2, 3, 4
riskPlot(fit, pbc3[pbc3$id == 2, ], prediction_time = c(2, 3, 4), horizon = 2, bio_i = 1)
```

The longitudinal sub-model `f(Y | T)` has the event time `T` as a
covariate, and the usual fit
([`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
on the patients with an event) leaves the censored patients out. With
many censored patients the events are mostly early ones, so the
event-time effect is extrapolated to the long event times of the
patients doing well, and risks are overestimated, increasingly so at
later landmarks.
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) also
uses the censored patients, who carry the information on long event
times: it maximizes the observed-data likelihood exactly (EM), which
needs no simulation and, without censoring, is the usual
maximum-likelihood fit. An interval-censored outcome,
`Surv(L, R, type = "interval2")`, is passed to
[`fitIntervalBJM()`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md).

How the event time enters matters. `exp(-years / 5)` changes most when
the event is near and levels off when it is far; a term linear in
`years` would have the biomarkers keep changing at the same rate however
far away the event is, and on `pbc3` it fits worse and underestimates
the risk. Compare forms on `fit$loglik`, the observed-data
log-likelihood (higher is better; penalize by `fit$n_parameters`, as in
AIC).

`fit$survival_fit_all` and `fit$long_fit_all` are the two sub-models,
which
[`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
and
[`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
also fit one at a time; the lower-level
[`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
and
[`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
take them, and the plotting and performance functions take either them
or the fit. The event time enters `long_sub_fixed` like any covariate,
transformed in the formula itself (`I(exp(-years / 5))`,
`ns(years, knots = c(2, 5))`, or
[`backwardTimeBasis()`](https://wenhaoli18.github.io/BJM/reference/backwardTimeBasis.md)
for terms in the time left to the event).

[`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
and
[`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
visualize these predictions for a single patient, taking the fit first
as [`predict()`](https://rdrr.io/r/stats/predict.html) does;
[`cmtPlot()`](https://wenhaoli18.github.io/BJM/reference/cmtPlot.md)
plots observed longitudinal trajectories stratified by eventual outcome,
as means or, with `type = "individual"`, one line per subject
(optionally aligned at the event time), and
[`cifPlot()`](https://wenhaoli18.github.io/BJM/reference/cifPlot.md)
plots the cumulative incidence of each event type.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) works on the
fitted sub-models and on
[`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
results, for model diagnostics and predicted biomarker distributions,
and
[`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
plots the time-dependent AUC and Brier score of the risk predictions
across landmark times, and
[`calibrationPlot()`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md)
compares predicted with observed risks.

For the full walkthrough — including how to choose the `bandcount1`/
`bandcount2`/`bandcount3` numerical-integration tuning parameters via a
convergence check, and what the input-validation error messages look
like — see
[`vignette("BJM-intro", package = "BJM")`](https://wenhaoli18.github.io/BJM/articles/BJM-intro.md);
the “Many censored subjects” article on the [package
website](https://wenhaoli18.github.io/BJM/) shows what using the
censored patients changes.

## References

- Shen F, Li L (2021). Backward joint model and dynamic prediction of
  survival with multivariate longitudinal data. *Statistics in
  Medicine*, 40(20), 4395–4409.
  [doi:10.1002/sim.9037](https://doi.org/10.1002/sim.9037)
- Li W, Wang S, Yin Z, Astor BC, Yang W, Greene TH, Li L (2026).
  Backward joint model for the joint dynamic prediction of time-to-event
  and longitudinal data: basic formulation and new developments.
  *Lifetime Data Analysis*, 32(3), 46.
  [doi:10.1007/s10985-026-09725-x](https://link.springer.com/article/10.1007/s10985-026-09725-x)
