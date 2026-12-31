# Fit the backward joint model

Fits both sub-models of the backward joint model \\f(T)\\ f(Y \mid T)\\
and returns everything that dynamic prediction needs
([`predict()`](https://wenhaoli18.github.io/BJM/reference/predict.fitBJM.md)):
the survival sub-model \\f(T \mid X)\\ (as
[`survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md);
with competing risks also the event-type model \\P(D \mid T)\\) and the
longitudinal sub-model \\f(Y \mid T)\\, a mixed model per biomarker (as
[`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)),
fit to **every** subject, the censored included.

**Why the censored subjects.** Fitting \\f(Y \mid T)\\ needs the event
time, so the usual fit
([`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
on the subjects with an observed event) leaves the censored subjects
out. That is valid when censoring is independent of \\(T, Y)\\, but
\\f(Y \mid T)\\ is then learned only over the event times seen among the
events, which are the early ones when many subjects are censored.
Prediction needs \\f(Y \mid T)\\ for every \\T\\ after the prediction
time, so for a patient doing well it extrapolates the event-time effect
beyond the data. With a large censored fraction this shifts the
predictive distribution of \\T\\ towards early events: risks are
overestimated, increasingly so at later landmarks, and in short
follow-up the ranking of patients can be lost too.

A censored subject's history says that \\T \> C\\ and how the biomarkers
behaved until \\C\\: the information on long event times. `fitBJM()`
maximizes the observed-data likelihood of the longitudinal sub-model, in
which a censored subject contributes \\\int_C^\infty f(Y \mid t, X)\\
dF(t \mid X) / S(C \mid X)\\ (with competing risks, summed over the
event type with \\P(D \mid T)\\), with the survival sub-model fit once.
Without censored subjects this is the usual maximum-likelihood fit of
the longitudinal sub-model.

**`method = "em"`** (the default) maximizes it exactly. The integral
runs over the survival sub-model's own support (its Breslow jump times
after \\C\\, merged into at most `n_grid` cells); with Gaussian
biomarkers the random effects integrate out in closed form, so the
E-step needs no simulation and the EM (accelerated by SQUAREM) converges
to the maximum-likelihood fit: no Monte Carlo error, the same result on
every run, and standard errors of the fixed effects from the observed
information (Louis' method). The random-effects covariance is estimated
jointly across biomarkers, and with competing risks the event-type model
\\P(D \mid T)\\ is refit in the same EM. Fit without censoring it is the
[`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html)
maximum-likelihood fit.

**`method = "sem"`** fills in \\T \> C\\ by stochastic EM, then by
multiple imputation, as
[`fitIntervalBJM`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
does for interval censoring: it draws each censored subject's \\T\\ from
\\f(T \mid T \> C, Y, X) \propto f(Y \mid T, X) f(T \mid X)\\
([`imputeEventTime()`](https://wenhaoli18.github.io/BJM/reference/imputeEventTime.md);
with competing risks \\(T, D)\\ jointly), refits
[`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
on everyone, repeats for `n_burnin` iterations, then saves every
`n_thin`-th fit until `n_imputations` are saved and pools them
([`poolLongitudinalSub`](https://wenhaoli18.github.io/BJM/reference/poolLongitudinalSub.md)).
It is needed for ordinal biomarkers (`method = "em"` falls back to it),
and gives Rubin's-rules standard errors.

**Interval-censored event times.** With
`form_marginal_surv = Surv(L, R, type = "interval2") ~ ...` the event
time is only known to lie between two visits; `fitBJM()` then needs
`event_time`, the name of the event-time column of `long_sub_fixed`. The
survival sub-model is fit to the intervals
([`survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)),
and for a subject whose event was detected only the measurements up to
the last visit without it (\\L\\) enter the longitudinal sub-model.
`method = "em"` (the default) fits the longitudinal sub-model (and with
competing risks the event-type model, the event type taken as known once
detected) by the same exact EM, with the subject's term \\\int_L^R f(Y
\mid t) dF(t) / (S(L) - S(R))\\ computed over `n_grid` equal cells of
\\(L, R\]\\; a subject with \\L = R\\ enters with that event time.
`method = "sem"` uses the stochastic EM and multiple imputation of
[`fitIntervalBJM`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
instead, also selected when `n_burnin`, `n_imputations` or `n_thin` is
given without `method` (they take
[`fitIntervalBJM()`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)'s
defaults unless given), and used, with a message, for ordinal
biomarkers. By default only the subjects whose event was detected enter
the longitudinal fit (see `include_right_censored`). `biomarker_type`
and `survival_fit_all` do not apply; nor, with `method = "sem"`, do
`event_time_cap`, `refit_event_type`, `max_iter` and `tol`.

**Recurrent events with a frailty.** On the episodes of
[`buildRecurrentEpisodes`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md),
`form_marginal_surv` can have a gamma frailty,
`Surv(gap, event_any) ~ covariates + frailty(id)`, for patients who
differ in how often they recur (see
[`updateFrailty`](https://wenhaoli18.github.io/BJM/reference/updateFrailty.md)).
The subjects are still the episodes, so group the random effects by
episode (e.g. `~ time_in_episode | episode_id`); the frailty links a
patient's episodes. A censored (open) episode's length beyond its
censoring time is then averaged over its patient's frailty given all of
their episodes: a patient whose other gaps were short is expected to
recur sooner. With `frailty_score` among the covariates of a biomarker
in `long_sub_fixed`, the biomarker shares the frailty, as with
`longitudinalSub(frailty = )` (see
[`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)):
`fitBJM()` adds the column (each patient's expected log frailty given
all of their episodes) and takes the score's error variance off the
random intercept's, with the same two checks that the data can determine
its coefficient. For a censored episode, the score is that given each
length the EM averages over: a patient whose open episode ends soon is
probably frail. To predict, pass the fit through
[`updateFrailty`](https://wenhaoli18.github.io/BJM/reference/updateFrailty.md)
with the earlier episodes of the patients to predict for. With
`frailty_score`, [`predict()`](https://rdrr.io/r/stats/predict.html)
supports `type = "risk"` and `"recurrent_count"`. A frailty needs
`method = "em"` and continuous biomarkers.

**Beyond the follow-up.** Nothing in the data says how \\f(Y \mid T)\\
or \\P(D \mid T)\\ change with \\T\\ beyond the last follow-up time
\\\tau\\: an event time there enters both sub-models at \\\tau\\
(`event_time_cap`), in the fit and in every prediction made with it.
Only the probability \\S(\tau)\\ of the survival tail then enters a
censored subject's likelihood, and a prediction whose window ends by
\\\tau\\ does not depend on how the survival sub-model extrapolates: the
denominator's integral beyond \\\tau\\ is \\f(Y \mid \tau) S(\tau)\\.
Without the cap (`event_time_cap = Inf`) the event-time effect of
`long_sub_fixed` is extrapolated there instead, and a term linear in
\\T\\ can drift. Either way the censored subjects inform a term linear
in \\T\\ mostly through the extrapolation: in a simulation where the
biomarker kept changing linearly with \\T\\ beyond follow-up, the capped
fit's event-time coefficient was 20\\ small and the uncapped fit's
standard error about half its empirical standard deviation, while a fit
to the subjects with an event was valid. With a backward-time term that
fades away from the event (below) the default fit was unbiased, with
accurate standard errors, and more precise than the fit to the subjects
with an event.

A term in the backward time \\u = T - s\\ (a term whose expression uses
both the event time and `time_variable`, such as
`I(exp(-(years - year)/2))` or those of
[`backwardTimeBasis`](https://wenhaoli18.github.io/BJM/reference/backwardTimeBasis.md))
has its own follow-up: backward times up to \\\tau\\ are observed at
every visit time \\s\\. Such a term is evaluated at \\\min(T - s,
\tau)\\, not at \\\min(T, \tau) - s\\, which would place every censored
subject's visits at most \\\tau - s\\ before the event and so make their
late visits look close to it. The biomarker's mean then still changes
with \\T\\ up to \\s + \tau\\, so the survival sub-model's extrapolated
tail on \\(\tau, \tau + s\]\\ enters the fit (a censored subject's EM
states run up to \\\tau\\ plus its last visit time) and predictions
within the follow-up. Terms in \\T\\ alone (`I(exp(-years/3))`,
`log(years)`, and interactions such as `year:years`) are held at
\\\min(T, \tau)\\. With `method = "sem"`, whose
[`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html) fits see a single
event-time column, a formula that uses the event time both directly and
through the backward time keeps \\\min(T, \tau)\\ for every term (with a
message); write the direct terms through `survival_variable_all` to
avoid this.

**How well it works.** In simulations from a joint model in which the
biomarker drives the hazard (so that the backward model's \\f(Y \mid
T)\\ is only an approximation), with 60% of 500 subjects censored by 2-6
years, the usual fit on the events with `years` entering linearly
overestimated the 2-year risk by 20, 27 and 40% at landmarks 1, 2 and 3
years, and its correlation with the true risk fell to 0.68. With
`method = "em"` the mean predicted risk was within 0.3% (natural spline
in \\T\\) to 1.4% (linear) of that of the same model fit with every
subject's true event time revealed, i.e. the bias from censoring was
gone; what remained (up to 6-9% at landmark 3, and calibration slopes
above 1 for less flexible forms) was the same with the true event times,
from the form of \\f(Y \mid T)\\. A flexible event-time effect such as
`splines::ns(years, knots = ...)`, safe once the censored subjects are
in the fit, did best; compare forms with `fit$loglik` (higher is better,
penalized by `fit$n_parameters`). The fit took about 2 seconds, against
about 35 for `method = "sem"`.

In 5-fold cross-validation on `pbc3` (three biomarkers, death with
transplantation competing, landmarks 1-3 years, 3-year window, 10 random
splits), predicted over observed cumulative incidence of death was 1.04,
1.11 and 1.18 for the usual fit, and 0.95, 1.00 and 0.99 for `fitBJM()`
with `I(exp(-years / 5))` (0.93-1.00 with a natural spline), with the
same or slightly higher AUC. With `years` entering linearly, `fitBJM()`
underestimated instead (0.79-0.87), and its log-likelihood was 22 below
that of `exp(-years / 5)` at the same number of parameters: biomarkers
seldom keep changing at the same rate however far away the event is.
Compare forms on `fit$loglik`.

Predictions **beyond** \\\tau\\ still rest on the survival sub-model's
tail, which
[`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
can only extrapolate; in earlier simulations (stochastic EM, no cap)
risks at 8-12 years with 3-5 years of follow-up were too low by
0.14-0.60, and unbiased to within 0.02 with a tail borrowed from an
external cohort with longer follow-up
([`survivalSubExternal`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md)),
which can be passed in `survival_fit_all`.

## Usage

``` r
fitBJM(
  data_survival,
  data_fit_all,
  form_marginal_surv,
  long_sub_fixed,
  long_sub_random,
  time_variable,
  form_conditional_cr = NULL,
  survival_variable_all = NULL,
  survival_trans_function = NULL,
  biomarker_type = NULL,
  method = c("em", "sem"),
  event_time_cap = NULL,
  n_burnin = 5,
  n_imputations = 3,
  n_thin = 1,
  n_grid = 40,
  baseline = c("spline", "piecewise"),
  df = NULL,
  survival_fit_all = NULL,
  refit_event_type = TRUE,
  max_iter = 1000,
  tol = 1e-09,
  seed = NULL,
  event_time = NULL,
  include_right_censored = FALSE
)
```

## Arguments

- data_survival:

  One row per subject: event or censoring time, event indicator, the
  survival covariates and the subject id (the grouping variable of
  `long_sub_random`; for recurrent events, the episode).

- data_fit_all:

  As in
  [`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md):
  one data frame per biomarker (or one shared data frame), long format,
  for **every** subject, with the event (or censoring) time in the
  column used in `long_sub_fixed`. For a censored subject, the
  event-time column, the event-type column and the columns named in
  `survival_variable_all` are set by the fit.

- form_marginal_surv, form_conditional_cr:

  As in
  [`survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md):
  `Surv(time, status) ~ covariates` and the optional event-type model,
  whose event type must here be coded 0/1 (a number or `TRUE`/`FALSE`,
  not a factor) and known for every subject with an event. The
  event-time variable of `form_marginal_surv` must be the one used in
  `long_sub_fixed`. `Surv(L, R, type = "interval2") ~ covariates` for
  interval-censored event times, and `+ frailty(id)` for a gamma frailty
  with recurrent events (see Description). Without a frailty,
  `+ cluster(id)` makes the standard errors robust to the correlation
  between a patient's episodes: those of the survival sub-model and,
  with the exact EM, of the longitudinal one. The estimates and
  predictions do not change.

- long_sub_fixed, long_sub_random, biomarker_type:

  As in
  [`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  (`biomarker_type` for ordinal biomarkers). With a frailty in
  `form_marginal_surv`, `frailty_score` among a biomarker's covariates
  shares it with the biomarker (see Description).

- time_variable:

  Name of the visit-time column.

- survival_variable_all, survival_trans_function:

  Transformed event-time columns, as in
  [`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  (`NULL` if none).

- method:

  `"em"` (default) for the exact maximum-likelihood fit, `"sem"` for
  stochastic EM and multiple imputation (see Description).

- event_time_cap:

  Event times beyond it enter the sub-models at it (see Description); by
  default the survival sub-model's last follow-up time. `Inf` for no
  cap. A cap beyond the last follow-up (or `Inf`) makes the fit
  integrate over the survival sub-model's extrapolated tail up to the
  cap, so the fit then depends on that extrapolation.

- n_burnin:

  `method = "sem"`: stochastic-EM iterations before fits are saved. The
  chain starts from the fit on the subjects with an event, the one that
  overestimates risk, and with short follow-up needs a few iterations to
  leave it: in temporal hold-outs on `pbc2` cut at 3 years,
  predicted/observed was 1.15 after 1 iteration and settled at 1.06
  after 5; with 5 years of follow-up or on `prothro` 1 was enough.

- n_imputations:

  `method = "sem"`: number of saved fits. Predictions use their pooled
  coefficients; with enough burn-in, 1 and 3 imputations gave the same
  predictions on average, 3 with less Monte Carlo noise.

- n_thin:

  `method = "sem"`: iterations between saved fits. Consecutive fits are
  correlated, so for the pooled standard errors of the coefficients
  (Rubin's rules) a larger `n_thin` and more imputations are advisable;
  for prediction 1 is enough.

- n_grid:

  Cells (`"em"`) or grid points (`"sem"`) per censored subject for its
  event time.

- baseline, df:

  Baseline hazard of the survival model (see
  [`survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)).

- survival_fit_all:

  Optional right-censored survival sub-model to use instead of fitting
  one from `form_marginal_surv` and `form_conditional_cr`, e.g. from
  [`survivalSubExternal`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md).
  `form_marginal_surv` is still used to read each subject's time and
  status in `data_survival`.

- refit_event_type:

  With competing risks, refit the event-type model to every subject, the
  censored included (see Description); `FALSE` keeps the one fit on the
  subjects with an event.

- max_iter, tol:

  `method = "em"`: largest number of EM iterations, and the relative
  change in the log-likelihood over one accelerated step (SQUAREM, two
  or three EM iterations) taken as convergence.

- seed:

  Optional integer seed for `method = "sem"` (the global RNG state is
  restored).

- event_time:

  Interval-censored event times only: the name of the event-time column
  used in `long_sub_fixed`, as in
  [`fitIntervalBJM`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md).
  With right censoring it is the time of `form_marginal_surv`, and need
  not be given.

- include_right_censored:

  Interval-censored event times only: also use the right-censored
  subjects in the longitudinal fit, with their event time integrated
  (`"em"`) or imputed (`"sem"`) over \\(L, \infty)\\. What they say
  about the event-time effect rests on the survival model's tail beyond
  follow-up, which is treated as known. In simulations this was harmless
  when the biomarker's dependence on the event time fades away from it
  (accurate standard errors, more precise estimates), but when the
  biomarker kept changing with the event time far beyond follow-up
  (linear in it) the standard errors were about half the empirical
  standard deviation and the default event-time cap biased the
  estimates. `FALSE` by default, which was valid in both. See
  [`fitIntervalBJM`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md).

## Value

An object of class `"fitBJM"` (for interval-censored event times with
`method = "sem"`, of class `c("fitIntervalBJM", "fitBJM")`; see
[`fitIntervalBJM`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md);
with `method = "em"`, its `settings$interval` is `TRUE` and `posterior`
also holds the detected subjects' cells in \\(L, R\]\\).
[`predict()`](https://rdrr.io/r/stats/predict.html) uses it for dynamic
prediction and [`print()`](https://rdrr.io/r/base/print.html) shows a
short summary. With `method = "em"` it is a list with `survival_fit_all`
(with competing risks, the event-type model refit in the EM; its
observed-information covariance is `glm_fit$refit_info$vcov`, which
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
`survival_fit_all` use, while the glm's own
[`vcov()`](https://rdrr.io/r/stats/vcov.html) treats the censored
subjects' weighted event types as data), `long_fit_all` (the
maximum-likelihood fit, whose `varFix` are the observed-information
covariances of the fixed effects, and whose `em_diagnostics` holds the
fit's residuals and predicted random effects, by biomarker, which
`plot(fit$long_fit_all)` draws), `long_fit_all_list` and
`survival_fit_all_list` (the same, as one-element lists), `loglik` (the
observed-data log-likelihood: the longitudinal sub-model and, with
competing risks, the event-type model), `n_parameters`, `trace` (the
log-likelihood at the start and after each accelerated step, each of two
or three EM iterations; `settings$iterations` counts the EM iterations),
`posterior` (each censored subject's posterior over its event-time cells
and event types; with a frailty, also the log frailty's mean, `score`,
and `variance` given each cell), `settings`, and `time_variable`,
`survival_variable_all` and `survival_trans_function` (for
[`predict()`](https://rdrr.io/r/stats/predict.html)). With
`frailty_score`, `long_fit_all` has the element `frailty_link`, as from
`longitudinalSub(frailty = )`. With `method = "sem"`, a list with
`survival_fit_all` (with competing risks and `refit_event_type`, its
event-type coefficients averaged over the imputations, with their
Rubin's-rules covariance in `glm_fit$refit_info$vcov`;
`survival_fit_all_list` has one per imputation); `long_fit_all` (the
imputations combined); `long_fit_all_list` (one fit per imputation);
`pooled`
([`poolLongitudinalSub`](https://wenhaoli18.github.io/BJM/reference/poolLongitudinalSub.md)
of the fits, when `n_imputations > 1`); `imputed_T` (and, with competing
risks, `imputed_D`), censored subjects x imputations; `trace` (each
iteration's fixed effects, to check the chain has settled); `settings`;
and the three elements for
[`predict()`](https://rdrr.io/r/stats/predict.html).

## See also

[`predict.fitBJM`](https://wenhaoli18.github.io/BJM/reference/predict.fitBJM.md)
for dynamic prediction;
[`observedLongLogLik`](https://wenhaoli18.github.io/BJM/reference/observedLongLogLik.md)
to compare fits;
[`survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
and
[`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
to fit the sub-models one at a time;
[`plot.longitudinalSub.BJM`](https://wenhaoli18.github.io/BJM/reference/plot.longitudinalSub.BJM.md)
for `plot(fit$long_fit_all)`;
[`fitIntervalBJM`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
for the method used with interval censoring.

## Examples

``` r
# \donttest{
data(pbc3)
pbc3_surv <- pbc3[!duplicated(pbc3$id), ]
fit <- fitBJM(pbc3_surv, pbc3, Surv(years, status3) ~ age + sex,
              long_sub_fixed = serBilir ~ year + age + sex +
                I(exp(-years / 5)) + I(year * exp(-years / 5)),
              long_sub_random = ~ year | id, time_variable = "year")
fit
#> 
#> Backward joint model (fitBJM, exact EM)
#> 
#>   169 subjects with an event, 143 censored; event time held constant beyond 14.31
#>   EM converged after 48 iterations; observed-data log-likelihood -1358.62 (10 parameters)
#> 
#> Longitudinal sub-model, fixed effects (maximum likelihood):
#> 
#>   [1] serBilir
#>                         estimate std_error
#> (Intercept)              0.37690  0.251800
#> year                     0.03309  0.012960
#> age                     -0.01310  0.004007
#> sex                     -0.06973  0.129600
#> I(exp(-years/5))         2.72900  0.163600
#> I(year * exp(-years/5))  0.69070  0.053230
#> 
#> predict(x, newdata, prediction_time, horizon) makes dynamic predictions.

# patient 2's risk of an event within 3 years of year 3, from the history up to year 3
history <- pbc3[pbc3$id == 2 & pbc3$year <= 3, ]
predict(fit, newdata = history, prediction_time = 3, horizon = 3)
#> 
#> =================================================================
#>  Dynamic Prediction - Event Risk
#> -----------------------------------------------------------------
#>   Competing risks   : No
#>   Subjects          : 1
#> -----------------------------------------------------------------
#> 
#>  Subject Risk Prob
#>        2    0.1795
#> 
#> =================================================================
#> 

# a natural spline in the event time instead; compare on the log-likelihood
fit_ns <- fitBJM(pbc3_surv, pbc3, Surv(years, status3) ~ age + sex,
                 long_sub_fixed = serBilir ~ year + age + sex +
                   splines::ns(years, knots = c(2, 5)) +
                   year:splines::ns(years, knots = c(2, 5)),
                 long_sub_random = ~ year | id, time_variable = "year")
c(exp = fit$loglik - fit$n_parameters, ns = fit_ns$loglik - fit_ns$n_parameters)  # -AIC / 2
#>       exp        ns 
#> -1368.617 -1364.286 

# compare with the usual fit on the subjects with an event
usual <- longitudinalSub(pbc3[pbc3$status3 == 1, ],
                         list(serBilir ~ year + age + sex + years + years * year),
                         list(~ year | id))
observedLongLogLik(fit, pbc3_surv, pbc3, time_variable = "year")
#> [1] -1358.622
observedLongLogLik(list(long_fit_all = usual, survival_fit_all = fit$survival_fit_all),
                   pbc3_surv, pbc3, time_variable = "year")
#> [1] -1573.452
# }
```
