# Competing risks

Often a patient can have one of several events, and having one rules out
the others. In `pbc3`, a patient with primary biliary cirrhosis can die
or receive a liver transplant; once transplanted, the patient can no
longer die of the untreated disease. These are *competing risks*.
Treating the competing event as censoring overstates the risk of the
event of interest, so BJM models both event types together and predicts
the risk of each.

This article covers every step of an analysis with two competing event
types:

| Step | Function | With competing risks |
|----|----|----|
| Look at the data | [`cifPlot()`](https://wenhaoli18.github.io/BJM/reference/cifPlot.md) | cumulative incidence of each event type |
| Fit | [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) | `form_conditional_cr` adds a model for the event type; the biomarkers may depend on it |
| Predict | [`predict()`](https://rdrr.io/r/stats/predict.html) | the risk of each event type |
| Predict | `predict(type = "longitudinal")` | the biomarker’s future value, given no event of either type |
| Predict | [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md), [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md) | both risks in one plot |
| Simulate | [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md) | the event time *and* type of each simulated future |
| Evaluate | [`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md), [`calibrationPlot()`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md) | AUC, Brier score and calibration per event type |

``` r

library(BJM)
data(pbc3)
```

## The data

`pbc3` has one row per visit. Three columns describe the outcome, and
they are constant within a patient:

- `years`: time from registration to the event or to censoring;
- `status3`: 1 if the patient had *an* event (death or transplant), 0 if
  censored;
- `status4`: the event type, 0 for death and 1 for transplantation, and
  `NA` for a censored patient.

(`status5` codes the same information in one column, 0 censored, 1 death
and 2 transplant, which is the form
[`cifPlot()`](https://wenhaoli18.github.io/BJM/reference/cifPlot.md)
takes.)

``` r

first <- pbc3[!duplicated(pbc3$id), ]
table(event = first$status3, type = first$status4, useNA = "ifany")
#>      type
#> event   0   1 <NA>
#>     0   0   0  143
#>     1 140  29    0
```

Of the 312 patients, 140 died, 29 were transplanted and 143 were
censored. The cumulative incidence of each event type, estimated with
the Aalen–Johansen estimator, treats the other event correctly rather
than as censoring:

``` r

cifPlot(pbc3, survival_variable = "years", event_type_variable = "status5",
        event_labels = c("1" = "Death", "2" = "Transplant"))
```

![Cumulative incidence curves with 95% confidence bands for death and
transplantation over 15 years of follow-up; death reaches about 0.6
while transplantation levels off near
0.1.](competing-risks_files/figure-html/cif-1.png)

## Step 1: fitting the model with `fitBJM()`

The backward joint model writes the joint distribution of the event time
$`T`$ and the event type $`D`$ as

``` math
P(T, D) = f(T) \, P(D \mid T),
```

a model for when *some* event happens, and a model for which event it is
given when it happens.
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fits
both, from one row per patient, along with the biomarker models:

- `form_marginal_surv`, a Cox model for the time to the first event of
  either type (`status3`);
- `form_conditional_cr`, a logistic regression for the event type
  (`status4`). With the event time (`years`) in it, the chance of each
  type can change over time; it may enter as a plain term, a
  transformation or a spline. Beyond the last event time the model was
  fit on, the time effect is held constant (see “Things to watch for”).

The biomarker models are written as without competing risks, with the
event time (`years`) as a covariate. As in
[`vignette("BJM-intro")`](https://wenhaoli18.github.io/BJM/articles/BJM-intro.md),
it enters through $`\exp(-T/5)`$ and its interaction with the visit
time: the biomarkers change most when the event is near and level off
when it is far.

``` r

long_sub_fixed <- list(
  "serBilir" = serBilir ~ age + sex + year * I(exp(-years / 5)),
  "albumin"  = albumin  ~ age + sex + year * I(exp(-years / 5))
)
long_sub_random <- list("serBilir" = ~ year | id, "albumin" = ~ year | id)
fit <- fitBJM(first, pbc3,
              form_marginal_surv = Surv(years, status3) ~ age + sex,
              long_sub_fixed = long_sub_fixed, long_sub_random = long_sub_random,
              time_variable = "year",
              form_conditional_cr = status4 ~ years + age + sex)
```

[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) uses
every patient, the 143 censored ones included. A censored patient’s
event time and type are unknown: the fit averages the probability of
their measurements over the event times after their censoring time and
over the two types, weighted by the survival sub-model and the
event-type model, and refits the event-type model with them too (see the
[Censored
subjects](https://wenhaoli18.github.io/BJM/articles/censored-subjects.md)
article). Fit on the patients with an event only, the biomarker models
would learn the event-time effect from the early events alone and
extrapolate it to the long event times of the censored patients. With
`years` entering linearly that overstates the risk on `pbc3`; a bounded
form such as $`\exp(-T/5)`$ corrects the average risk there, but in
simulations not the individual ones (see that article).

The survival sub-model inside the fit:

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

“Cause 1” is the event type coded 0, death, and “cause 2” the type coded
1, transplantation, the same order the predictions below use. The
event-type model’s coefficients are log odds of transplantation against
death: older patients are much less likely to be transplanted, while the
timing of the event makes little difference (`years`, p = 0.75).

``` r

plot(fit$survival_fit_all)
```

![Forest plot in two panels: hazard ratios of the survival model, where
age is slightly above 1 and sex is below 1 with a wide interval, and
odds ratios of the event-type model for age, sex and event time, all
close to 1 except age, slightly below
1.](competing-risks_files/figure-html/plot-survival-1.png)

Without competing risks, leave `form_conditional_cr` out (or set it to
`NULL`): every prediction below then refers to the single event.

A biomarker may also depend on the event type, if its course before a
death differs from its course before a transplant. Add the event-type
column to the formula:

``` r

fit_by_type <- fitBJM(first, pbc3, Surv(years, status3) ~ age + sex,
                      list(serBilir ~ age + sex + year * I(exp(-years / 5)) + status4,
                           albumin  ~ age + sex + year * I(exp(-years / 5)) + status4),
                      long_sub_random, time_variable = "year",
                      form_conditional_cr = status4 ~ years + age + sex)
```

The event type is unknown for a censored patient in the fit and for a
patient being predicted; both average over it, so the prediction data
does not even need a `status4` column.

## Step 2: the risk of each event type with `predict()`

As in
[`vignette("BJM-intro")`](https://wenhaoli18.github.io/BJM/articles/BJM-intro.md),
we predict for patient 2 from their visits up to year 5. The outcome
columns are unknown at that time, so they are set to `NA`.

``` r

patient <- pbc3[pbc3$id == 2 & pbc3$year <= 5, ]
patient$years <- NA
patient$status4 <- NA
```

[`predict()`](https://rdrr.io/r/stats/predict.html) returns one risk per
event type: the probability that the patient’s *first* event happens
within `horizon` years of `prediction_time` and is of that type, given
that they were event-free at `prediction_time` and given their biomarker
history.

``` r

risk <- predict(fit, newdata = patient, prediction_time = 5, horizon = 3)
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
#>        2       0.1932       0.0082     0.2014
#> 
#> =================================================================
```

- `risk_prob_1` is the risk of event type 0 of `status4`, here
  **death**;
- `risk_prob_2` is the risk of event type 1, here **transplantation**;
- their sum is the risk of an event of either type.

Which event is `_1` and which is `_2` follows the coding of the
event-type variable: `_1` is its value 0 (or its first level, for a
factor). Recode it if you want the event of interest first.

The sum is the risk of an event of either type, which is also what a
model without the event-type part predicts. Here the two agree exactly,
because the biomarker models do not depend on the event type, so summing
over the types just gives back the single-event model:

``` r

fit_any <- fitBJM(first, pbc3, Surv(years, status3) ~ age + sex,
                  long_sub_fixed, long_sub_random, time_variable = "year")
risk_any <- predict(fit_any, newdata = patient, prediction_time = 5, horizon = 3)
c(death = unname(risk$risk_prob_1), transplant = unname(risk$risk_prob_2),
  sum = unname(risk$risk_prob_1 + risk$risk_prob_2), any_event = unname(risk_any$risk_prob_1))
#>       death  transplant         sum   any_event 
#> 0.193164599 0.008241416 0.201406015 0.201406015
```

Several patients can be predicted at once; patients who already had an
event before `prediction_time` are left out.

``` r

several <- pbc3[pbc3$id %in% c(2, 4, 5, 9) & pbc3$year <= 3, ]
several$years <- NA
several$status4 <- NA
risk_several <- predict(fit, newdata = several, prediction_time = 3, horizon = 3)
round(data.frame(death = risk_several$risk_prob_1, transplant = risk_several$risk_prob_2), 3)
#>   death transplant
#> 2 0.073      0.003
#> 4 0.576      0.034
#> 5 0.295      0.222
#> 9 0.652      0.253
```

The model with type-specific biomarker courses is used the same way. Its
risks differ a little, because the history now also says something about
which event is coming:

``` r

risk_by_type <- predict(fit_by_type, newdata = patient, prediction_time = 5, horizon = 3)
c(death = unname(risk_by_type$risk_prob_1), transplant = unname(risk_by_type$risk_prob_2))
#>      death transplant 
#> 0.18862543 0.01074296
```

## Step 3: future biomarker values with `predict(type = "longitudinal")`

`predict(type = "longitudinal")` predicts a biomarker’s value at
`prediction_time + horizon`, for a patient who is still event-free then.
With competing risks this means free of *both* events; the prediction
averages over the event types (and times) the patient may have later,
weighted by how likely each is.

``` r

bilirubin <- predict(fit, newdata = patient, prediction_time = 5, horizon = 1,
                     type = "longitudinal", bio_i = 1)
bilirubin
#> 
#> =================================================================
#>  Dynamic Prediction - Future Biomarker
#> -----------------------------------------------------------------
#>   Y grid range      : [-1.906, 4.04]  (201 points)
#>   Subjects          : 1
#> -----------------------------------------------------------------
#> 
#>  Subject MAP(Biomarker) Post.Mean Post.SD   2.5%  97.5%
#>        2         1.0662    1.0672  0.4918 0.1155 2.0185
#> 
#>   MAP = mode of the predictive density (Maximum A Posteriori)
#>   Posterior summaries from density grid of 201 points.
#> 
#> =================================================================
```

`bio_i` picks the biomarker (`1` is `serBilir`); with several, or
`NULL`, all of them are predicted in one call.

``` r

plot(bilirubin)
```

![Predicted density of patient 2's log bilirubin one year after year 5,
a single bell-shaped curve with a dashed line at its most likely value,
near 1.1.](competing-risks_files/figure-html/plot-longitudinal-1.png)

## Step 4: plotting a patient’s risks

[`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
fixes the landmark and lets the window grow: it shows the biomarker
history, the predicted future biomarker, and the risk of each event type
as the horizon increases (event type 1 is death, event type 2
transplantation).

``` r

predictPlot(patient, fit, prediction_time = 5, horizon = seq(0, 3, 0.5))
```

![Prediction plot for patient 2 at year 5: the observed bilirubin
history up to year 5, the predicted future bilirubin with widening
uncertainty bands from year 5 to 8, and the predicted risk of the two
event types growing with the horizon, death to about 0.19 by year 8 and
transplantation staying near
0.](competing-risks_files/figure-html/predict-plot-1.png)

[`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
instead fixes the window, here one year, and moves the landmark, so each
risk uses more of the history:

``` r

riskPlot(patient, fit, prediction_time = c(1, 2, 3, 4, 5), bio_i = 1, horizon = 1)
```

![Patient 2's bilirubin history from year 0 to 5 together with the
predicted one-year risks of the two event types at landmarks 1 to 5; the
risk of death rises slowly as bilirubin increases, and the
transplantation risk stays near
0.](competing-risks_files/figure-html/risk-plot-1.png)

## Step 5: simulated futures with `simulateTrajectory()`

[`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
draws complete futures from the model. With competing risks each draw
has an event time *and* an event type, in the `status4` column:

``` r

sims <- simulateTrajectory(patient, fit, prediction_time = 5, times = seq(5, 12, 0.5),
                           n_sim = 500, seed = 1)
draws <- sims[!duplicated(sims$sim), ]
table(type = draws$status4, event = draws$event, useNA = "ifany")
#>       event
#> type     0   1
#>   0      0 325
#>   1      0   7
#>   <NA> 168   0
```

The cumulative incidence of each event type computed from the draws is a
patient-specific version of the
[`cifPlot()`](https://wenhaoli18.github.io/BJM/reference/cifPlot.md)
above:

``` r

plot(sims, which = "event")
```

![Cumulative incidence of death and transplantation for patient 2 after
year 5, computed from 500 simulated event times: death rises to about
0.65 by year 14.3, mostly between years 6 and 11.5, and transplantation
stays below
0.05.](competing-risks_files/figure-html/simulate-plot-1.png)

## Step 6: evaluating the predictions

[`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
and
[`calibrationPlot()`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md)
report the time-dependent AUC, the Brier score and the calibration of
each event type separately; see the [Plotting with
BJM](https://wenhaoli18.github.io/BJM/articles/plotting.md) article for
an example on held-out data.

## Things to watch for

- **Two event types.** The event-type model is a logistic regression, so
  BJM handles two competing event types. Combine rarer types, or model
  them one against the rest.
- **The coding of the event type** decides which risk is `risk_prob_1`
  (value 0, or the first factor level) and which is `risk_prob_2`.
- **How the event time enters the biomarker models.** With the censored
  patients in the fit, the biomarker models also describe the long event
  times. A term linear in `years` has the biomarkers keep changing at
  the same rate however far away the event is: on `pbc3` it fits clearly
  worse than $`\exp(-T/5)`$ and underestimated the risk of death in
  cross-validation. Compare forms with `fit$loglik` (see
  [`vignette("BJM-intro")`](https://wenhaoli18.github.io/BJM/articles/BJM-intro.md)).
- **Censored patients** have an `NA` event type.
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  uses them in the Cox model and, averaging over their unknown event
  time and type, in the biomarker models and (with the default
  `refit_event_type = TRUE`) in the event-type model.
- **The event time in the event-type model, beyond the follow-up.** The
  predictions integrate over event times after the last follow-up, where
  the event-type model has no data. There the survival sub-model holds
  the time effect at its value at the last event time the model was fit
  on (`cr_time_cap = "auto"` in
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md),
  reported by [`print()`](https://rdrr.io/r/base/print.html)) instead of
  extrapolating it. In a hold-out on `pbc3` with 3 years of follow-up,
  extrapolating a linear `years` effect doubled the predicted 8-10-year
  incidence of transplantation and cut that of death by a third; held
  constant, both were within 14% of the observed. `cr_time_cap = 5`
  holds it constant from 5 years on, `cr_time_cap = Inf` extrapolates
  it: fit the survival sub-model with
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  and pass it to
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) as
  `survival_fit_all`.
- **Few events of one type.**
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  (through
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md))
  warns when one event type has fewer than 10 events. The risk of each
  type (not the all-cause risk) is then unreliable whatever the form of
  the event-type model; an external cohort with longer follow-up,
  through
  [`survivalSubExternal()`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md),
  can supply the missing information.
- **The outcome columns are unknown for a new patient.** Set `years` and
  `status4` to `NA` in the prediction data, or leave `status4` out.
