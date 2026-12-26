# Getting started with BJM

## Overview

BJM fits a *backward joint model* of multivariate longitudinal outcomes
and time-to-event data, and uses it to make **dynamic predictions**:
given a patient’s longitudinal history up to some `prediction_time`,
predict their risk of an event (and, if desired, their future biomarker
values) conditional on survival to that point.

The model factorizes the joint distribution of the event time $`T`$ and
the biomarkers $`Y`$ as $`f(T)\,f(Y \mid T)`$: a survival sub-model for
$`T`$ and a longitudinal sub-model, one mixed model per biomarker, with
$`T`$ as a covariate. Two functions do the work:

1.  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
    fits both sub-models;
2.  [`predict()`](https://rdrr.io/r/stats/predict.html) combines them to
    predict a patient’s event risk over a future horizon, a biomarker’s
    future value, or the distribution of the event time.

This vignette walks through both on the `pbc3` data set that ships with
the package, shows the two sub-models inside the fit, and covers two
practical questions that come up once the mechanics are working: how to
choose the `bandcount1`/`bandcount2`/`bandcount3` numerical-integration
tuning parameters, and what happens when the functions are called with
malformed inputs.

``` r

library(BJM)
#> Loading required package: survival
data(pbc3)
```

`pbc3` is in long format: one row per longitudinal measurement, with
baseline covariates (`age`, `sex`, …) repeated on every row for a given
patient, and event-time variables (`years`, `status3`, …) that are also
constant within patient.

## Fit the model with `fitBJM()`

[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) takes
the survival data, one row per patient, and the longitudinal data, in
long format, for **every** patient.

- `form_marginal_surv` is a standard
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
  formula for the overall event, here death or transplantation
  (`status3`), with its covariates.
- `form_conditional_cr` is optional: supply it when there is more than
  one competing event type and you want to predict event-specific risk
  (here, `status4` distinguishes the two causes among patients who had
  *some* event).
- `long_sub_fixed` and `long_sub_random` give each biomarker’s
  fixed-effects and random-effects formula, as same-length, same-order
  lists. The event time `years` enters the fixed effects, here through
  $`\exp(-T/5)`$ and its interaction with the visit time `year`: this is
  what links the biomarkers to the event.
- `time_variable` names the visit-time column.

``` r

pbc3_surv <- pbc3[!duplicated(pbc3$id), ]

long_sub_fixed <- list(
  "serBilir" = serBilir ~ age + sex + year * I(exp(-years / 5)),
  "albumin"  = albumin  ~ age + sex + year * I(exp(-years / 5))
)
long_sub_random <- list(
  "serBilir" = ~ year | id,
  "albumin"  = ~ year | id
)

fit <- fitBJM(
  data_survival = pbc3_surv,
  data_fit_all = pbc3,
  form_marginal_surv = Surv(years, status3) ~ age + sex,
  form_conditional_cr = status4 ~ years + age + sex,
  long_sub_fixed = long_sub_fixed,
  long_sub_random = long_sub_random,
  time_variable = "year"
)

fit
#> 
#> Backward joint model (fitBJM, exact EM)
#> 
#>   169 subjects with an event, 143 censored; event time held constant beyond 14.31
#>   EM converged after 63 iterations; observed-data log-likelihood -2229.61 (28 parameters)
#> 
#> Longitudinal sub-model, fixed effects (maximum likelihood):
#> 
#>   [1] serBilir
#>                        estimate std_error
#> (Intercept)            0.358400  0.250800
#> age                   -0.012690  0.003991
#> sex                   -0.063030  0.128900
#> year                   0.009129  0.014130
#> I(exp(-years/5))       2.705000  0.164100
#> year:I(exp(-years/5))  0.753800  0.057110
#> 
#>   [2] albumin
#>                        estimate std_error
#> (Intercept)            4.173000  0.104100
#> age                   -0.004822  0.001647
#> sex                   -0.155200  0.053170
#> year                  -0.039930  0.006978
#> I(exp(-years/5))      -0.792300  0.077750
#> year:I(exp(-years/5)) -0.311200  0.034700
#> 
#> Event-type model:
#> (Intercept)       years         age         sex 
#>     5.65600    -0.02898    -0.15300     0.02109 
#> 
#> predict(x, newdata, prediction_time, horizon) makes dynamic predictions.
```

The longitudinal sub-model has the event time as a covariate, and 143 of
the 312 patients are censored: for them only $`T > C`$ is known. Leaving
them out, as fitting the mixed models to the patients with an event
would, learns $`f(Y \mid T)`$ only from the events, which are mostly the
early ones, and extrapolates it to the long event times of the patients
doing well; predicted risks then come out too high, increasingly so at
later landmarks.
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) keeps
them: a censored patient contributes the probability of their
measurements averaged over the event times after $`C`$, weighted by the
survival sub-model. With the default `method = "em"` this observed-data
likelihood is maximized exactly; the printout shows the EM’s convergence
and the fixed effects with their standard errors. Without censored
patients the fit is the usual maximum-likelihood fit of the mixed
models.

How the event time enters matters. $`\exp(-T/5)`$ changes most when the
event is near and levels off when it is far: a patient’s biomarkers look
much the same whether their event is 10 or 15 years away. A term linear
in `years` would have them keep changing at the same rate however far
away the event is. `fit$loglik`, the observed-data log-likelihood,
compares forms fit to the same data (higher is better; penalize by
`fit$n_parameters`, as in AIC, when the numbers of parameters differ):

``` r

fit_linear <- fitBJM(
  data_survival = pbc3_surv,
  data_fit_all = pbc3,
  form_marginal_surv = Surv(years, status3) ~ age + sex,
  form_conditional_cr = status4 ~ years + age + sex,
  long_sub_fixed = list(
    "serBilir" = serBilir ~ age + sex + year * years,
    "albumin"  = albumin  ~ age + sex + year * years
  ),
  long_sub_random = long_sub_random,
  time_variable = "year"
)

c(exp5 = fit$loglik, linear = fit_linear$loglik)
#>      exp5    linear 
#> -2229.614 -2249.198
c(exp5 = fit$n_parameters, linear = fit_linear$n_parameters)
#>   exp5 linear 
#>     28     28
```

The linear form fits clearly worse, and in cross-validation on `pbc3` it
underestimated the risk of death, while $`\exp(-T/5)`$ and a natural
spline in `years` were calibrated; the “Many censored subjects” article
on the package website has the details.

Two other kinds of data use the same function. An interval-censored
outcome, `Surv(L, R, type = "interval2")`, where the event is only known
to lie between two visits, is fit by the same EM, integrating the event
time over its interval; ordinal biomarkers (`biomarker_type`) are fit by
stochastic EM (`method = "sem"`). The articles on the package website
cover both.

## Missing biomarker values

The mixed models use every visit at which a biomarker was measured,
which is already valid when values are missing at random, so incomplete
follow-up usually needs no special treatment.
[`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md)
can fill in missing biomarker values first, which helps mainly when many
patients never had some biomarker measured; see the [Missing data
imputation](https://wenhaoli18.github.io/BJM/articles/missing-data-imputation.html)
article on the package website.

## Predict event risk with `predict()`

To predict for a patient, pass their measurements *up to*
`prediction_time` — later measurements would not be available yet in a
real prediction setting. Below we predict, for patient 2, the risk of
each event type within one year of `year = 5`.

``` r

history <- pbc3[pbc3$id == 2 & pbc3$year <= 5, ]

risk <- predict(fit, newdata = history, prediction_time = 5, horizon = 1)
risk
#> 
#> =================================================================
#>  Dynamic Prediction - Event Risk
#> -----------------------------------------------------------------
#>   Competing risks   : Yes
#>   Subjects          : 1
#> -----------------------------------------------------------------
#> 
#>  Subject Cause 1 Risk Cause 2 Risk Total Risk
#>        2       0.0361       0.0016     0.0377
#> 
#> =================================================================
```

`risk_prob_1` and `risk_prob_2` are the predicted probabilities of
experiencing each of the two competing event types (here death and
transplantation, `status4` = 0 and 1) within the one-year horizon,
conditional on the patient’s longitudinal history and survival to
`prediction_time`. (`risk_prob_2` is `NULL` when the model was fit
without `form_conditional_cr`.)

`newdata` holds one data frame used for every biomarker, or a list with
one per biomarker. It needs the visit time, the biomarkers and the
covariates of the formulas, but not the patient’s event time or event
type, which are unknown at the time of prediction. Several patients are
predicted at once by passing all their rows.

[`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
draws a patient’s predicted risks at several landmarks, each from the
history up to it, with a biomarker’s observed values (`bio_i`). Given
the whole follow-up, it also marks how that ended. Patient 81’s risk of
death within a year rose with their serum bilirubin, and they died
shortly before year 7:

``` r

riskPlot(fit, pbc3[pbc3$id == 81, ], prediction_time = 1:6, horizon = 1, bio_i = 1)
```

![](BJM-intro_files/figure-html/risk-plot-1.png)

## Predict a future biomarker value

`type = "longitudinal"` answers a different question: not *whether* an
event happens, but what a biomarker’s value is likely to be at
`prediction_time + horizon`, conditional on survival to that time.
`bio_i` selects the biomarker(s) by position (`1` = `serBilir` here);
naming exactly one biomarker returns a single result, while naming more
than one (or leaving `bio_i = NULL` for every biomarker) returns a named
list of results.

``` r

bio_pred <- predict(fit, newdata = history, prediction_time = 5, horizon = 1,
                    type = "longitudinal", bio_i = 1)

bio_pred$Y_predict
#>        2 
#> 1.066171
```

`Y_predict` is the MAP (most likely) predicted value;
`Y_density`/`Y_all` give the full predicted density over a grid of
candidate values, which is what
[`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
visualizes (see
[`?predictPlot`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)).

`type = "event_time_distribution"` gives the predictive distribution of
the event time itself: its distribution function at several horizons and
its quantiles, e.g. the 10% quantile is a time the patient outlives with
probability 0.9.

``` r

predict(fit, newdata = history, prediction_time = 5, horizon = c(1, 3, 5),
        type = "event_time_distribution")
#> Predictive distribution of the event time at prediction_time = 5
#> 
#> P(T <= prediction_time + h | history, T > prediction_time):
#>       h1    h3   h5
#> 2 0.0377 0.201 0.42
#> 
#> Quantiles of T (absolute times):
#>    10%  50%  90%
#> 2 6.72 10.6 28.2
```

## The two sub-models

`fit$survival_fit_all` and `fit$long_fit_all` are the two sub-models, of
the same kind as those
[`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
and
[`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
fit one at a time:

``` r

fit$survival_fit_all
#> 
#> Call:
#> survivalSub(form_marginal_surv = Surv(years, status3) ~ age + sex,
#>             form_conditional_cr = status4 ~ years + age + sex)
#> 
#> Data Descriptives:
#>   Number of subjects        : 312
#>   Number of events          : 169
#>   Cause-1 events (status4 = 0) : 140
#>   Cause-2 events (status4 = 1) : 29
#> 
#> =================================================================
#>  Marginal Survival Sub-model  [Cox PH]
#> -----------------------------------------------------------------
#>  Formula: Surv(years, status3) ~ age + sex
#> 
#>          Coef exp(Coef)        SE      z p-value   
#> age  0.020411  1.020621  0.007584  2.691 0.00712 **
#> sex -0.497707  0.607923  0.207078 -2.403 0.01624 * 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#>   n = 312,  events = 169
#>   Concordance       = 0.570  (se = 0.0226)
#>   Likelihood ratio  = 14.20  on 2 df,  p = 0.0008263
#>   Wald test         = 15.29  on 2 df,  p = 0.0004776
#>   Score (logrank)   = 15.50  on 2 df,  p = 0.0004299
#> 
#> =================================================================
#>  Conditional Competing-Risks Sub-model  [Logistic GLM]
#> -----------------------------------------------------------------
#>  Formula: status4 ~ years + age + sex
#> 
#>                 Coef       SE      z  p-value    
#> (Intercept)  5.65622  1.70478  3.318 0.000907 ***
#> years       -0.02898  0.08919 -0.325 0.745242    
#> age         -0.15305  0.03076 -4.976  6.5e-07 ***
#> sex          0.02109  0.77150  0.027 0.978192    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#>   Fit by fitBJM() to every subject, the censored with their posterior event
#>   time and type; standard errors from the observed information.
#>   Time effect held constant beyond years = 13.89 (cr_time_cap)
#> =================================================================
```

[`predict()`](https://rdrr.io/r/stats/predict.html) passes them, with
the time variable and the other settings of the fit, to
[`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
[`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
and
[`predictEventTime()`](https://wenhaoli18.github.io/BJM/reference/predictEventTime.md),
which can also be called directly, e.g. on sub-models fit separately:

``` r

predictRisk(history, fit$long_fit_all, fit$survival_fit_all,
            prediction_time = 5, horizon = 1, time_variable = "year",
            survival_variable_all = NULL, survival_trans_function = NULL)
#> 
#> =================================================================
#>  Dynamic Prediction - Event Risk
#> -----------------------------------------------------------------
#>   Competing risks   : Yes
#>   Subjects          : 1
#> -----------------------------------------------------------------
#> 
#>  Subject Cause 1 Risk Cause 2 Risk Total Risk
#>        2       0.0361       0.0016     0.0377
#> 
#> =================================================================
```

[`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md),
[`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md),
[`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
and
[`calibrationPlot()`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md)
take the fit first, then the data, as
[`predict()`](https://rdrr.io/r/stats/predict.html) does. With the
sub-models instead, they take the data first, then the two sub-models
and these settings, as
[`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
above.

The event time enters `long_sub_fixed` like any covariate, and is best
transformed in the formula itself, as `I(exp(-years / 5))` above, or
with `splines::ns(years, knots = c(2, 5))`; the “Nonlinear terms”
vignette also covers terms in the time left to the event. A
transformation stored as a column of the data instead (such as
`Tyears1`, …, `Tyears4` in `pbc3`) must be named in
`survival_variable_all`, with the function that computes it from the
event time in `survival_trans_function`, so that
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) and
the prediction functions can recompute it for every candidate event
time.

## Choosing `bandcount1`, `bandcount2`, `bandcount3`

The predictions are computed by numerical integration over
patient-specific time and biomarker grids. The `bandcount*` arguments,
passed through [`predict()`](https://rdrr.io/r/stats/predict.html),
control how fine those grids are:

- **`bandcount1`** (risk only) is the number of grid points spanning the
  prediction window itself, from `prediction_time` to
  `prediction_time + horizon`. This is the numerator of the risk
  probability.
- **`bandcount2`** is the number of grid points spanning the time after
  the prediction window, up to an `upper_bound` set internally to where
  every at-risk patient’s model-based probability of still being
  event-free has become negligible. This approximates “integrating out
  to infinity” for the denominator that normalizes the risk probability.
  A wider follow-up range needs a larger `bandcount2` to keep the grid
  spacing comparable.
- **`bandcount3`** (biomarker values only) is the number of points in
  the candidate-biomarker-value grid (`Y_all`) used to build the
  predicted density and locate its mode (`Y_predict`). It controls the
  resolution of the density curve, not a time integral.

Larger values give more accurate, smoother results at the cost of more
computation. There is no universal “correct” value, because it depends
on how quickly the underlying hazard and biomarker trajectories change
and on the length of follow-up in your data. By default (`"auto"`) the
risk prediction runs a **convergence check** for you, doubling
`bandcount1` and `bandcount2` from small starting values until the risks
change by less than 1%. The same check by hand: run the prediction with
given values, then with every `bandcount*` doubled, and confirm the
results barely move.

``` r

risk_default <- predict(fit, newdata = history, prediction_time = 5, horizon = 1,
                        bandcount1 = 10, bandcount2 = 20)

risk_doubled <- predict(fit, newdata = history, prediction_time = 5, horizon = 1,
                        bandcount1 = 20, bandcount2 = 40)

abs(risk_default$risk_prob_1 - risk_doubled$risk_prob_1)
#>            2 
#> 5.290391e-06
abs(risk_default$risk_prob_2 - risk_doubled$risk_prob_2)
#>            2 
#> 2.613081e-07
```

If doubling the `bandcount*` values changes the result by more than you
can tolerate, keep doubling until it doesn’t; if it barely changes
anything (as above), the smaller, cheaper value is fine to use. The same
check applies to `bandcount3` for biomarker values;
[`?checkBandcountConvergence`](https://wenhaoli18.github.io/BJM/reference/checkBandcountConvergence.md)
runs it with more control over the tolerance.

## Friendly error messages

The functions validate their arguments before doing any model fitting or
numerical integration, so common mistakes fail fast with a message that
names the offending argument — instead of a cryptic error from deep
inside [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) or
list indexing. For example, a negative horizon:

``` r

predict(fit, newdata = history, prediction_time = 5, horizon = -1)
#> Error:
#> ! `horizon` must be >= 0 (the length of the window after prediction_time), not -1.
```

or a formula referencing a column that doesn’t exist:

``` r

longitudinalSub(pbc3, serBilir ~ year + not_a_column, ~ year | id)
#> Error:
#> ! Variable(s) used in `long_sub_fixed[[1]]/long_sub_random[[1]]` not found in `data_fit_all[[1]]`: not_a_column.
```

## Where to go next

- The articles on the [package
  website](https://wenhaoli18.github.io/BJM/) cover competing risks,
  plotting, categorical (ordinal or binary) biomarkers, missing data
  imputation, many censored subjects (what using the censored patients
  changes, and how to choose the form of the event-time effect),
  interval-censored and recurrent events, and simulated futures in more
  depth.
- [`?predictPlot`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
  and
  [`?riskPlot`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
  visualize the predictions for a single patient.
- [`?cmtPlot`](https://wenhaoli18.github.io/BJM/reference/cmtPlot.md)
  plots observed longitudinal trajectories stratified by eventual
  outcome, as means or, with `type = "individual"`, one line per
  subject, optionally aligned at the event time; useful for checking
  whether a biomarker looks informative before fitting.
- [`?cifPlot`](https://wenhaoli18.github.io/BJM/reference/cifPlot.md)
  plots the cumulative incidence of each (competing) event type.
- [`?performancePlot`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
  evaluates the risk predictions (time-dependent AUC and Brier score)
  across landmark times, ideally on held-out data, and
  [`?calibrationPlot`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md)
  compares the predicted with the observed risks.
- [`?imputeLongitudinal`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md)
  and
  [`?poolLongitudinalSub`](https://wenhaoli18.github.io/BJM/reference/poolLongitudinalSub.md)
  impute missing biomarker values and pool the fits to several
  completions (see “Missing biomarker values” above).
