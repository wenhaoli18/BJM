# Changelog

## BJM 0.3.2

### Deprecated

- [`fitIntervalBJM()`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
  is deprecated: call
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  with `event_time` and `method = "sem"`, which gives the same fit (the
  same class, `"fitIntervalBJM"`, and estimates). It still works, with a
  deprecation warning.
  [`?fitIntervalBJM`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
  still describes the stochastic EM and its fit.

### New features

- [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  fits interval-censored event times (`Surv(L, R, type = "interval2")`)
  by an exact EM by default (`method = "em"`). A subject whose event was
  detected in (L, R\] contributes their biomarker history integrated
  over the interval, weighted by the survival sub-model, over `n_grid`
  equal cells; with competing risks the event-type model is fit in the
  same EM. There is no Monte Carlo error, and the standard errors come
  from the observed information. In simulations (300 subjects, 100
  replicates) the estimates were unbiased, with 95% coverage for the
  event-time coefficient, and 91-98% for every coefficient with
  competing risks (150 replicates). The EM gave the same estimates and
  standard errors as the stochastic EM, about 20 times faster.

  - The stochastic EM and multiple imputation of
    [`fitIntervalBJM()`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
    remain available as `method = "sem"`. They are also selected when
    `n_burnin`, `n_imputations` or `n_thin` is given without `method`,
    and are used for ordinal biomarkers.
  - Right-censored subjects stay out by default. With
    `include_right_censored = TRUE` the fit treats the survival model’s
    tail beyond follow-up as known. In simulations the standard errors
    were then about half the empirical SD when the biomarker was linear
    in the event time, but accurate (and the estimates more precise)
    when its dependence on the event time faded away from it.

- New
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md),
  the package’s main function, fits both sub-models, the longitudinal
  one to **every** subject, the censored included, and the new
  [`predict()`](https://rdrr.io/r/stats/predict.html) method makes
  dynamic predictions with the fit:
  `predict(fit, newdata = history, prediction_time = 3, horizon = 3)`
  for the risk of each event type, `type = "longitudinal"` for a
  biomarker’s future value, `type = "event_time_distribution"` for the
  distribution of the event time and, for recurrent events fit to the
  episodes of
  [`buildRecurrentEpisodes()`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md),
  `type = "recurrent_count"` for the number of recurrences in the
  window. [`predict()`](https://rdrr.io/r/stats/predict.html) passes the
  sub-models, the time variable and the event-time transformations of
  the fit to
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md),
  [`predictEventTime()`](https://wenhaoli18.github.io/BJM/reference/predictEventTime.md)
  and
  [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md),
  and a patient’s history needs no event-time or event-type column. The
  usual fit estimates `f(Y | T)` on the subjects with an event, which
  with many censored subjects are the early events, so prediction
  extrapolates the event-time effect to long event times and tends to
  overestimate risk, more so at later landmarks.
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  maximizes the observed-data likelihood, in which a censored subject’s
  `f(Y | T)` is averaged over the survival sub-model’s distribution of
  `T > C`. It takes any right-censored data: without censored subjects
  it is the [`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html)
  maximum-likelihood fit, and it fits interval-censored outcomes,
  `Surv(L, R, type = "interval2")`, too (see above). The README and the
  introductory vignette now use
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) and
  [`predict()`](https://rdrr.io/r/stats/predict.html). During
  development the function was called
  [`fitImputedBJM()`](https://wenhaoli18.github.io/BJM/reference/BJM-deprecated.md),
  which still works, with a deprecation warning.

- [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md),
  [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md),
  [`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md),
  [`calibrationPlot()`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md)
  and
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  take a
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fit
  first, then the data, as
  [`predict()`](https://rdrr.io/r/stats/predict.html) does:
  `riskPlot(fit, patient, prediction_time = c(2, 3, 4), horizon = 2)`,
  `performancePlot(fit, data, prediction_time = c(1, 3, 5), horizon = 2)`
  and
  `simulateTrajectory(fit, history, prediction_time = 3, times = 3:8)`.
  The fit supplies the survival sub-model, the time variable and the
  event-time transformations, so their usage shows only the fit, the
  data, the times and the function’s own options. In
  [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md),
  `bio_i` chooses the biomarker, and `prediction` and `density` are
  `TRUE` or `FALSE` (with the sub-models they are still `bio_his`,
  `bio_pred` and `density`, `NULL` to leave a part out). A call with the
  data first and the two sub-models, as in 0.3.1, works as before, by
  position or by name; so does the data first and the fit.
  [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
  takes a
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fit
  in place of `long_fit_all`. As for
  [`predict()`](https://rdrr.io/r/stats/predict.html), the history
  passed to
  [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md),
  [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md),
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  and
  [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
  needs no event-time or event-type column.
  `checkBandcountConvergence(predict, fit, newdata = history, ...)`
  checks the bandcounts of
  [`predict()`](https://rdrr.io/r/stats/predict.html) (`type = "risk"`
  or `"longitudinal"`). Sub-models and settings work as before. The
  examples of
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md),
  [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
  and
  [`checkBandcountConvergence()`](https://wenhaoli18.github.io/BJM/reference/checkBandcountConvergence.md)
  now use
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md),
  the first on two biomarkers, the second on recurrent-event episode
  data.

- `cmtPlot(type = "individual")` draws one line per patient: every
  patient, or with `condi_time2event` the patients the conditional mean
  trajectories are computed from, coloured by `event_type_variable` or
  `status_variable`, and with `align = "event"` against the time left to
  the event. It replaces
  [`spaghettiPlot()`](https://wenhaoli18.github.io/BJM/reference/BJM-deprecated.md),
  which still works, with a deprecation warning. In
  [`cmtPlot()`](https://wenhaoli18.github.io/BJM/reference/cmtPlot.md),
  `condi_time2event`, `event_type_variable`, `event_type` and
  `survival_variable` now default to `NULL`.

- [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  fits by exact EM (`method = "em"`, the default): the
  maximum-likelihood fit of the longitudinal sub-model to every subject,
  in place of stochastic EM. A censored subject’s likelihood integrates
  `f(Y | T)` over the survival sub-model’s own distribution of `T > C`
  (its Breslow jumps, merged into `n_grid` cells); with Gaussian
  biomarkers the random effects integrate out in closed form, so the
  E-step needs no simulation. The EM is accelerated by SQUAREM, gives
  the same fit on every run, refits the competing-risks event-type model
  in the same likelihood, estimates the random-effects covariance
  jointly across biomarkers, and reports the observed-data
  log-likelihood (`$loglik`, to compare forms of the event-time effect),
  the number of parameters and standard errors of the fixed effects from
  the observed information (Louis’ method). It is 5-15 times faster than
  `method = "sem"` (2 s against 35 s with 500 subjects and one
  biomarker, 5 s against 27 s on `pbc3` with three biomarkers and
  competing risks). Ordinal biomarkers fall back to `"sem"`. A subject
  with no measurement of a biomarker (a biomarker never measured for
  some patients, a recurrent-event episode without visits) adds nothing
  to that biomarker’s likelihood, and its event time is weighted by its
  other biomarkers and the survival sub-model, as in `"sem"`. The fitted
  `lme()` objects in `fit$long_fit_all` carry the EM’s coefficients,
  residual variance and standard errors, but still hold the starting
  fit’s residuals, random effects and log-likelihood. With censored
  subjects, its printout therefore gives the numbers of subjects and
  observations the EM used, the censored included, in place of `lme()`’s
  log-likelihood, AIC and BIC. The EM fit’s own residuals and predicted
  random effects are in `fit$long_fit_all$em_diagnostics`, and
  `plot(fit$long_fit_all)` draws them (`which = "residuals"`, `"qq"`,
  `"ranef"`): a censored subject’s average the mixed model’s over the
  posterior of its event time, and are drawn in a second color with
  their own smoother or Q-Q line. Without censoring they are the mixed
  model’s usual ones. The plotting article shows an example.

- `fitBJM(method = "sem")` draws each censored subject’s `T > C` from
  `f(Y | T) f(T)` (with competing risks, `T` and the event type
  jointly), refits on everyone by stochastic EM and pools the
  imputations, as it does for interval censoring.

- The event-type model that
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  refits with competing risks now prints standard errors from the
  observed information (exact EM; Louis’ method) or by Rubin’s rules
  (stochastic EM), and the numbers of events of each type. It used to
  print the [`glm()`](https://rdrr.io/r/stats/glm.html) summary of the
  data expanded over the censored subjects’ event times, whose standard
  errors were too small (by about a quarter on `pbc3`) and whose event
  counts included the expanded rows.

- [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  checks `survival_variable_all` and `survival_trans_function` against
  the data when it fits, as the prediction functions do: a transformed
  event-time column that its function does not reproduce is an error at
  fit time.

- [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  caps the event time at `event_time_cap`, by default the survival
  sub-model’s last follow-up time `tau`: an event time beyond it enters
  the longitudinal and event-type sub-models at `tau`, in the fit and in
  every prediction made with it
  ([`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md),
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md),
  …), since nothing in the data says how they change with `T` there.
  Only the probability `S(tau)` of the survival tail then enters the
  fit, and a prediction whose window ends by `tau` no longer depends on
  how the survival sub-model is extrapolated. `Inf` restores the
  extrapolated event-time effect.

- In simulations from a joint model in which the biomarker drives the
  hazard (60% of 500 subjects censored by 2-6 years), the usual fit on
  the events with a linear event-time effect overestimated the 2-year
  risk by 20%, 27% and 40% at landmarks 1, 2 and 3 years (correlation
  with the true risk down to 0.68). With `method = "em"` the mean
  predicted risk was within 0.3-1.4% of that of the same model fit with
  every subject’s true event time revealed: the bias from censoring was
  gone. The remaining error was the same with the true event times,
  i.e. from the form of `f(Y | T)`; a natural spline in the event time,
  safe now that the censored subjects are in the fit, did best.

- In 5-fold cross-validation on `pbc3` (three biomarkers, death with
  transplantation competing, landmarks 1-3 years, 3-year window, 10
  random splits), predicted over observed cumulative incidence of death
  was 1.04, 1.11 and 1.18 for the usual fit and 0.95, 1.00 and 0.99 for
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  with `I(exp(-years / 5))` (0.93-1.00 with a natural spline; 0.96-1.01
  with stochastic EM), with the same or slightly higher AUC. With
  `years` entering linearly,
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  underestimated instead (0.79-0.87), and its log-likelihood was 22
  lower at the same number of parameters: compare forms on `fit$loglik`.
  The bounded form alone also corrects the mean of the events-only fit
  on `pbc3` (0.97-1.03), but not its individual risks: in the simulation
  above their correlation with the true risk fell to 0.66 at landmark 3,
  against 0.87-0.97 with
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md).
  See the “Many censored subjects” article on the package website and
  `simulations/pbc3-cv` in the source repository.

- Recurrent events: the survival sub-model of
  [`buildRecurrentEpisodes()`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md)
  episodes can now have a gamma frailty shared by each patient’s
  episodes, `Surv(gap, event_any) ~ covariates + frailty(id)`, and the
  new
  [`updateFrailty()`](https://wenhaoli18.github.io/BJM/reference/updateFrailty.md)
  – **experimental** – attaches each patient’s frailty distribution
  given their earlier episodes (gamma, with shape `1/theta + D` and rate
  `1/theta + H`: their number of events and the cumulative hazard they
  were exposed to) for
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
  and the other prediction functions to average over.
  [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
  draws the frailty on each simulated path, given the earlier episodes
  and the length drawn for the open one, and carries it on to the later
  episodes. In simulations with a strong frailty (2,000 patients to fit,
  12 repetitions; `simulations/frailty` in the source repository), the
  coefficients of age and sex went from about 40% too small to within 7%
  of the truth, the inflated effect of the episode number (+36%) to -3%,
  and the calibration slope of the expected count at the 2nd discharge
  from 0.85 to 0.94 (0.98 for a model that knows each patient’s true
  frailty). The next-event predictions ranked patients better with the
  history but were too moderate (calibration slope 1.15-1.38) when the
  biomarker also depends on the frailty; the next item fixes that.
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  computes the baseline hazard of a frailty fit with the fitted
  frailties as offsets: before, a `frailty(id)` term was accepted but
  [`survival::basehaz()`](https://rdrr.io/pkg/survival/man/basehaz.html),
  which leaves them out, gave a baseline hazard about a third of the
  right one in the simulations, and predictions came out too low. Only a
  gamma frailty is supported;
  [`transportBJM()`](https://wenhaoli18.github.io/BJM/reference/transportBJM.md),
  [`survivalSubExternal()`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md)
  and interval-censored outcomes refuse a frailty term.

- Recurrent events: the longitudinal sub-model can now share the
  survival sub-model’s frailty – **experimental**.
  `longitudinalSub(..., biomarker ~ ... + frailty_score, frailty = surv_fit)`
  shifts the biomarker’s mean with each patient’s log frailty.
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and
  [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
  then average over the frailty given both the earlier episodes and the
  open episode’s labs.
  [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
  draws the frailty together with the open episode’s length and carries
  it on to the later episodes. You do not supply `frailty_score`:
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  computes it as each training patient’s expected log frailty given all
  their episodes (regression calibration), and corrects the random
  intercept’s variance for its error (`$frailty_link`). In the same
  simulations, where the biomarker also depends on the frailty, the
  next-event predictions’ calibration slope at the 2nd / 3rd discharge
  went from 1.15 / 1.38 to 0.96 / 1.02, about that of a model that knows
  each patient’s true frailty (0.99 / 1.00), and the expected count’s
  from 0.94 / 1.09 to 0.96 / 0.98 (0.98 / 0.98). With a biomarker that
  does not depend on the frailty, the coefficient of `frailty_score`
  came out near 0 and the predictions did not change. When the frailty’s
  variance is estimated near 0, the data cannot determine the
  coefficient, and
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  fits without `frailty_score`, with a warning. Only
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and
  [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
  take such a fit, and only for continuous biomarkers. The other
  functions that use the longitudinal sub-model refuse it, and
  [`poolLongitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/poolLongitudinalSub.md)
  cannot pool it yet.

- Recurrent events:
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  takes a frailty – **experimental**. With
  `form_marginal_surv = Surv(gap, event_any) ~ covariates + frailty(id)`,
  the exact EM averages an episode still open at the end of follow-up
  over the gaps of its own patient, given the patient’s frailty from all
  of their episodes: a patient whose other gaps were short is expected
  to recur sooner. With `frailty_score` in `long_sub_fixed`, the
  biomarker shares the frailty, as with `longitudinalSub(frailty = )`:
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  adds the column, corrects the random intercept’s variance, and fits
  without the score, with a warning, when the data cannot determine its
  coefficient. For an episode still open, the score is the patient’s
  expected log frailty given each length the EM averages over – a
  patient whose open episode ends soon is probably frail – and the
  correction averages its error variance the same way (`$posterior` has
  both). The lengths beyond the last follow-up, where an
  `event_time_cap` beyond it or a backward-time term places some of
  them, are averaged over the frailty too.
  [`updateFrailty()`](https://wenhaoli18.github.io/BJM/reference/updateFrailty.md)
  takes the fit and attaches the patients’ earlier episodes, and
  [`predict()`](https://rdrr.io/r/stats/predict.html) then makes the
  predictions (`type = "risk"` and `"recurrent_count"` for a fit with
  `frailty_score`). A frailty needs `method = "em"` and continuous
  biomarkers. In a simulation of the backward model with a gamma frailty
  (variance 1) and a third of the episodes open at the end of follow-up,
  the EM’s fixed effects were unbiased with `frailty(id)` (every bias
  within 1.5 standard errors); without it the effect of the gap was
  biased (-0.006, 4.7 standard errors), and the biomarker model fit to
  the episodes that ended was unbiased but its standard errors 1.3-2.2
  times as large (`simulations/frailty/em_bias.R`). In the simulations
  of the recurrent-events article (12 repetitions of 2,000 patients),
  the frailty in both sub-models calibrated the expected count about as
  well as a model that knows each patient’s true frailty, and the next
  event much better than `frailty(id)` alone. With a gamma frailty, the
  next-event calibration slopes at the 2nd / 3rd discharge were 0.94 /
  0.95, against 1.07 / 1.15 with `frailty(id)` alone and 0.96 / 0.97
  with the true frailty; with a strong log-normal frailty, which the
  gamma frailty only approximates, 0.88 / 0.94, against 1.06 / 1.31 and
  0.99 / 0.99. Fit to the episodes that ended only, as
  `longitudinalSub(frailty = )` does, the same model predicted as
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)’s
  did with the gamma frailty, and calibrated the next event better with
  the log-normal one (0.96 / 1.02; `simulations/frailty/eval4.R`).
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) now
  also stops when `data_survival` has more than one row per subject of
  `long_sub_random`, as for episodes with the random effects grouped by
  patient (`~ 1 | id`) instead of by episode, which gave a meaningless
  fit.

- `fitBJM(method = "sem")` now defaults to
  `n_imputations = 3, n_thin = 1` (was 5 and 2): 8 stochastic-EM
  iterations instead of 14, about 1.5 times faster. In temporal
  hold-outs on `pbc2` and `prothro` (burn-in 1-10, imputations 1-5,
  three seeds each) predictions did not change beyond Monte Carlo noise
  (about 0.01 in predicted/observed) once the burn-in was at least 5,
  which is kept: with 3 years of follow-up on `pbc2` fewer burn-in
  iterations left part of the overestimation of the starting fit. For
  pooled standard errors of the coefficients, use a larger `n_thin`.

- [`survivalSubExternal()`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md)
  now splices the baseline (`splice = TRUE`, the default): the study’s
  own Breslow estimate up to its last follow-up, and the external
  cohort’s shape only beyond it. Before, the joint fit’s baseline was
  used throughout, so the external cohort also shaped the study’s hazard
  within its follow-up; in the `pbc2`/`prothro` hold-outs this pulled
  within-follow-up predicted/observed down to 0.65-0.88 in `prothro`
  (non-proportional arms), against 0.95-0.97 spliced, whatever the
  hazard ratio. `splice = FALSE` gives the old behaviour.

- [`survivalSubExternal()`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md)
  gains `tail_hr`, which fixes the hazard ratio of the study against the
  external cohort instead of estimating it from the overlap, for a
  sensitivity analysis of the borrowed tail or to use prior knowledge.
  With short follow-up the estimate can be noisy, and the proportional
  hazards assumption carries the noise to the whole tail: in a temporal
  hold-out on `pbc2` (D-penicillamine arm as the study, cut at 3 years;
  placebo arm as the external cohort) the estimate was 0.66 against 0.86
  on the full data, and 5-10-year risks came out at 0.68 of the
  observed; `tail_hr = 1` gave 0.90, and `tail_hr` from 0.8 to 1.25 gave
  0.77-1.04. `$external` now also reports `hazard_ratio_estimated` and
  `tail_hr_fixed`.

- The survival time may now enter the competing-risks event-type model
  (`form_conditional_cr`) through a transformation or an interaction,
  e.g. `status4 ~ pmin(years, 5) + age`; it used to be restricted to a
  plain main effect. Prediction integrates over event times beyond the
  last follow-up, where a linear effect extrapolates the event-type
  probabilities on the logit scale. In a temporal hold-out on `pbc2`
  (follow-up cut at 5 years, death vs transplantation), the linear
  `years` coefficient was +0.53 against -0.08 on the full data, and the
  8-10-year cumulative incidence of transplantation was overestimated
  1.5-fold and that of death underestimated by about 30%, with the
  all-cause risk right. Holding the effect constant beyond the
  follow-up, `status ~ pmin(years, 5) + ...`, brought these to 1.1 and
  0.87. No form of the event-type model helps when the follow-up holds
  too few events of one type (8 transplants with a 3-year cut).

- [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  now holds the event-type model’s time effect constant beyond the
  largest event time it was fit on (new argument
  `cr_time_cap = "auto"`), so `pmin(years, tau)` no longer has to be
  written into `form_conditional_cr` by hand, and splines and
  interactions of the survival time are covered too. The fit is
  unchanged; only predictions beyond that time are. A number sets the
  time (the model is then fit on the capped survival time), and
  `cr_time_cap = Inf` extrapolates as before; fits saved by earlier
  versions are not capped. In a temporal hold-out on `pbc3` (follow-up
  cut at 3 years, `status4 ~ years + age + sex`, survival sub-model
  alone from time 0), the predicted 8-10-year cumulative incidence of
  transplantation went from 1.9-2.4 times the observed to 0.91-1.01
  times, and that of death from 0.57-0.70 to 0.86-0.93 times (all-cause
  0.88-0.93); with the full follow-up these predictions did not change.
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  (both methods) and
  [`fitIntervalBJM()`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
  cap the censored subjects’ event times when they refit the event-type
  model, `transportBJM(update_event_type = TRUE)` recomputes the cap on
  the target,
  [`survivalSubExternal()`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md)
  passes `cr_time_cap` on, and
  [`print()`](https://rdrr.io/r/base/print.html) reports the cap.

- [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  warns when the event-type model has fewer than 10 events of one type.
  Holding the time effect constant then removes the bias of the
  extrapolation but not the noise: in the hold-out above (8
  transplants), bootstrap refits put the 10-year cumulative incidence of
  transplantation at 1.01 times the observed in the median, but 95% of
  them between 0.41 and 1.66 times (0.62-1.30 with the 29 transplants of
  the full follow-up); leaving the time effect out narrowed the range at
  the cost of bias (median 0.69). Only more information helps: with half
  of `pbc3` as the study (cut at 3 years, about 4 transplants) and the
  other half as the external cohort of
  [`survivalSubExternal()`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md),
  which fits the event-type model to both, the range narrowed from
  0.36-2.06 to 0.56-1.22.

- New
  [`observedLongLogLik()`](https://wenhaoli18.github.io/BJM/reference/observedLongLogLik.md)
  gives the observed-data log-likelihood of the longitudinal sub-model,
  with the censored subjects contributing through `T > C`, to compare
  longitudinal fits – for instance the scale of a bounded event-time
  effect such as `I(exp(-years / 5))`.

- [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) no
  longer stops when the starting fit on the subjects with an event is
  singular (few events): the chain then starts from everyone. Its help
  page now says plainly that beyond the last follow-up it is only as
  good as the survival tail – in simulations it underestimated 8-12-year
  risks by 0.14-0.60 with the default tail and was unbiased with
  [`survivalSubExternal()`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md).

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and
  [`predictEventTime()`](https://wenhaoli18.github.io/BJM/reference/predictEventTime.md)
  warn, once per session, when the prediction reaches beyond the
  survival sub-model’s last follow-up time.
  `options(BJM.check_extrapolation = FALSE)` turns it off.

- [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  takes `biomarker_type`, so ordinal biomarkers are fit with
  [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) as in
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  (they were fit as continuous), and
  [`observedLongLogLik()`](https://wenhaoli18.github.io/BJM/reference/observedLongLogLik.md)
  uses the copula densities for them.

- [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  refits the competing-risks event-type model on every draw
  (`refit_event_type = TRUE`), accepts a ready survival sub-model
  (`survival_fit_all`, e.g. from
  [`survivalSubExternal()`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md)),
  and reports the survival tail’s truncation warning once instead of
  once per subject and draw.

- New
  [`survivalSubExternal()`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md)
  – **experimental** – fits the survival sub-model to the study and an
  external cohort with longer follow-up (an earlier device generation, a
  registry) with a generation indicator, so the baseline hazard beyond
  the study’s follow-up is borrowed from the external cohort under
  proportional hazards instead of extrapolated. It tests proportionality
  on the overlap (`cox.zph`); prediction data without the generation
  column are taken as the study.

- New
  [`predictEventTime()`](https://wenhaoli18.github.io/BJM/reference/predictEventTime.md)
  – **experimental** – returns each patient’s predictive distribution of
  the event time in one pass: the CDF at several horizons (equal to
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)’s
  risk, summed over event types) and its quantiles, e.g. a time the
  patient outlives with probability 0.9.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  now warns, once per session, when the longitudinal sub-model has no
  more subjects than the survival sub-model has events while at least
  30% of the subjects are censored, pointing to
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md).
  `options(BJM.check_complete_case = FALSE)` turns it off.

- Internal:
  [`imputeEventTime()`](https://wenhaoli18.github.io/BJM/reference/imputeEventTime.md)
  draws the event type of a right-censored subject under competing risks
  (returned in the `"event_type"` attribute).

- New
  [`backwardTimeBasis()`](https://wenhaoli18.github.io/BJM/reference/backwardTimeBasis.md)
  adds a piecewise-linear basis in the backward time `u = T - s` (event
  time minus visit time) to `long_sub_fixed`, as terms
  `I(abs(years - year - c))`, one per cut point `c`. Use it when a
  biomarker changes with the time left until the event, for example when
  it accelerates shortly before the event. A term in `T`, `s` and
  `T * s` can only describe such a change as linear in `u`.
  [`survivalTrans()`](https://wenhaoli18.github.io/BJM/reference/survivalTrans.md)
  terms are functions of `T` alone and do not help here. The new terms
  are evaluated at every integration grid point from the formula, so
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  and
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  support them without `survival_variable_all`/`survival_trans_function`
  entries
  ([`vignette("nonlinear-terms")`](https://wenhaoli18.github.io/BJM/articles/nonlinear-terms.md)).

- New
  [`transportBJM()`](https://wenhaoli18.github.io/BJM/reference/transportBJM.md)
  – **experimental** – adapts a fitted survival sub-model to a new
  population (e.g. a new hospital) whose event rates differ, keeping the
  longitudinal sub-model. The backward factorization `f(T) f(Y | T)`
  makes this a *label shift* problem: if how a biomarker evolves before
  an event is the same in both populations, only `f(T)` needs to change.
  `method = "baseline"` re-estimates the baseline hazard on target
  outcomes with the source hazard ratios as an offset; `"recalibrate"`
  also fits a calibration slope; `"unlabeled"` needs no target outcomes
  at all, only biomarker histories, and estimates a proportional shift
  of the baseline hazard by maximizing their marginal likelihood
  `prod_i int f(Y_i | T) f_alpha(T) dT` (the denominator of
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)),
  optionally relative to the same estimate on source histories
  (`data_source`), which cancels misfit common to both. The result
  replaces `survival_fit_all` everywhere in the package.

- [`predict()`](https://rdrr.io/r/stats/predict.html) –
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  and
  [`predictEventTime()`](https://wenhaoli18.github.io/BJM/reference/predictEventTime.md)
  – predicts a patient with no measurement at all of some biomarker up
  to `prediction_time` from the biomarkers they have. Given the event
  time, the patient’s measurements and the unmeasured biomarker’s random
  effects are jointly normal, so those random effects integrate out
  exactly: the prediction is that of the measured biomarkers’ part of
  the model (their mixed models and their block of `Sigma_fit`), for
  continuous and ordinal biomarkers alike.
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  also predicts the unmeasured biomarker itself, from the others through
  the correlation of the random effects, and a patient without any
  measurement from their covariates alone, given survival to
  `prediction_time` (with a warning), as
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  already did. Such a patient used to get no prediction (`NA` with a
  warning, or an error when predicted alone). A response column missing
  from `data_predict_all` is an error that says so: the column must be
  there, with `NA` where the biomarker was not measured. With one data
  frame per biomarker, a patient needs a row in the first, which holds
  the survival sub-model’s covariates.
  [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
  with a longitudinal sub-model that shares the frailty likewise uses
  the biomarkers a patient has; it used to skip such a patient, or
  ignore their other biomarkers when the first was missing.

- `fitBJM(method = "sem")` and
  [`fitIntervalBJM()`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
  draw the event time of a subject with no measurement of some biomarker
  from the biomarkers it has; they used to draw it from the survival
  sub-model alone. Likewise
  [`observedLongLogLik()`](https://wenhaoli18.github.io/BJM/reference/observedLongLogLik.md)
  counts such a subject, which it used to leave out, so its value
  changes for data with such subjects.
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)’s
  exact EM already used them.

- `transportBJM(method = "unlabeled")` uses a patient with some missing
  biomarker values from the measurements they have; it used to leave
  such a patient out. A patient without any measurement is still left
  out, with a warning, and a missing response column is an error.

- Robust standard errors for recurrent episodes: with `cluster(id)` in
  the survival formula,
  `Surv(gap, event_any) ~ age + episode + cluster(id)`,
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  keeps [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)’s
  robust standard errors and adds a sandwich covariance for the
  event-type model (`glm_fit$cluster_vcov`), and
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)’s
  exact EM uses a sandwich for its longitudinal fixed effects and the
  event-type model it refits too, each clustered by patient. Without it,
  their standard errors treat a patient’s episodes as independent and
  are too small. The estimates and predictions do not change;
  [`print()`](https://rdrr.io/r/base/print.html) says which standard
  errors are robust.
  [`cluster()`](https://rdrr.io/pkg/survival/man/cluster.html) and a
  frailty term together are an error, as the frailty already models the
  correlation.

- In `predict(type = "recurrent_count")`, `stay_lengths` can be a
  `function(row, k, n)` that draws the stay lengths for the patient
  whose episode `row` has just ended in a recurrence, so that the stay
  can depend on the patient’s covariates and on the episode, instead of
  being resampled from one pooled vector.

### Performance

- [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)’s
  exact EM is 1.4-1.8 times faster: 3.4 s against 2.4 s on `pbc3` with
  two biomarkers and a competing risk, and 64 s against 35 s with 16
  copies of it (5,000 patients). Each iteration used to group the states
  and subjects again (with
  [`rowsum()`](https://rdrr.io/r/base/rowsum.html) and a loop over the
  subjects); that grouping is now worked out once, before the
  iterations. The estimates agree with those before to within 1e-8 of
  their size, with the same number of iterations.
- `predict(type = "longitudinal")`,
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  and
  [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
  predict a continuous biomarker 3-7 times faster: with the default
  `"auto"` grids, 7.7 s against 35 s for 160 `pbc3` patients (two
  biomarkers, a competing risk), and 0.4 s against 2.9 s for 10. A
  patient’s rows, covariance and means, which do not depend on the
  candidate value, are worked out once per biomarker instead of once per
  candidate value and grid, and the candidate value, which enters a
  single residual, is handled by a quadratic in it instead of a solve
  for each value. The predicted values agree with those before to within
  1e-10 of their size, the densities to within 1e-13. Fits with an
  ordinal biomarker take the copula path as before.
- Fits and predictions with ordinal biomarkers are faster.
  - With two ordinal random effects (an ordinal biomarker with a random
    intercept and slope, or two with a random intercept each) the
    probability of a patient’s observed categories is now computed by
    two-dimensional adaptive Gauss-Hermite quadrature instead of
    [`mvtnorm::pmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/pmvnorm.html)’s
    Monte Carlo. Its error is below 1e-4 (that of `pmvnorm()` was up to
    1.4e-3), and the results no longer depend on random numbers. On
    `pbc3`, the model of the categorical-biomarkers article with
    `ascites` added (an ordinal random intercept each for `edema` and
    `ascites`) took 73 s to fit against 36 minutes, and 2.9 s against 79
    s to predict for 30 patients. Three or more ordinal random effects
    still use `pmvnorm()`.
  - Predicting a continuous biomarker’s value in a model with two
    ordinal random effects computes that probability at 15 candidate
    values and interpolates the others, as with `pmvnorm()`: 11 s for 15
    `pbc3` patients, against 31 s with `pmvnorm()` and 37 s computing
    every value, and within 1e-6 of the latter.
  - The joint random-effects covariance of the Gaussian copula is
    estimated for all subjects at once instead of subject by subject,
    3-5 times faster, with the same result to within 1e-8.
  - The stochastic EM’s event-time draws tabulate the survival model’s
    baseline hazard once per iteration instead of once per subject.
  - The article’s model itself (one ordinal random intercept) took 33 s
    against 51 s; a simulated fit with a random intercept (300 subjects)
    17 s against 25 s, with the same estimates.
- The event-time draws of `fitBJM(method = "sem")` are faster, although
  each now also works out where its cells sit (see the first item under
  Bug fixes): ten iterations on `pbc3` take 11.5 s against 13.1 s. The
  slope of the baseline hazard’s extrapolation is computed in closed
  form (it called [`lm()`](https://rdrr.io/r/stats/lm.html) whenever the
  baseline was read past its table), and the survival sub-model’s pieces
  for a grid
  ([`conditional_survival_setup()`](https://wenhaoli18.github.io/BJM/reference/conditional_survival_setup.md))
  are worked out once instead of up to four times; this also speeds up
  the grids of the predictions. Neither changes a result by more than
  1e-15 of its size.

### Bug fixes

- The integrals behind every prediction did not converge to the model’s
  value as their grids were refined:
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  (and [`predict()`](https://rdrr.io/r/stats/predict.html)),
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  and
  [`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md),
  [`predictEventTime()`](https://wenhaoli18.github.io/BJM/reference/predictEventTime.md)
  beyond its fine grid, the frailty-link risk,
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md),
  [`observedLongLogLik()`](https://wenhaoli18.github.io/BJM/reference/observedLongLogLik.md)
  and
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)’s
  stochastic EM. Each grid cell was evaluated at its midpoint, but the
  Breslow baseline hazard puts a cell’s probability on the event times
  in it, and the equal-probability cells of the grid beyond
  `prediction_time` spread a jump over the event-free stretch next to
  it: the cell holding the last event time also spanned the stretch from
  there to the last follow-up, however fine the grid. On `pbc3` the risk
  was off by up to 0.3% at any grid; with the events after year 7
  censored it was off by 0.014 (3%) at landmark 6, and `"auto"`
  bandcounts warned that they had not converged. Each cell is now
  evaluated at its mean event time under the survival sub-model,
  averaged over the patients predicted for
  ([`cell_centers()`](https://wenhaoli18.github.io/BJM/reference/cell_centers.md)).
  The risk now agrees with the exact sum over the Breslow event times to
  1e-8 at fine grids (and to 5e-5 with the default `"auto"` bandcounts
  on `pbc3`), and the predictive density of a biomarker with an
  independent calculation to 1e-6 (8e-4 before). At coarse grids the
  predictions are much closer to their limits: at 10 and 20 cells the
  risks of the package’s reference test moved by up to 6%, from up to
  7.1% off their fine-grid values to 0.4%, and a frailty-link risk at 6
  and 12 cells is 0.2924 (0.3024 before) against 0.2926 at 200 and 400.
  [`observedLongLogLik()`](https://wenhaoli18.github.io/BJM/reference/observedLongLogLik.md)
  now converges to
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)’s
  log-likelihood as `n_grid` grows (it was off by 0.02 at any `n_grid`).

- The stochastic EM (`fitBJM(method = "sem")`),
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md),
  [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
  and the frailty-link risk drew an event time uniformly within its grid
  cell, which could put it where the survival sub-model has no
  probability: between two event times, or between the last event time
  and the last follow-up. It is now drawn from the survival sub-model
  within the cell
  ([`draw_within_cells()`](https://wenhaoli18.github.io/BJM/reference/draw_within_cells.md)),
  so within the follow-up the draws are event times of the Breslow
  estimate.

- [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  and [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  failed with “wrong number of contrast matrix rows” when a factor
  covariate of a continuous biomarker had a level without any data
  (e.g. left over from subsetting), which
  [`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html) drops. The
  levels kept for prediction now leave it out too.

- Prediction with an ordinal biomarker failed with “contrasts can be
  applied only to factors with 2 or more levels” when one of its
  covariates was a character column, or a factor holding only the
  patient’s own level: the design was built from the patient’s rows
  alone. It now uses the levels of the data the model was fit on, as for
  a continuous biomarker.

- A patient with a missing value of a covariate of the survival
  sub-model gets no prediction (`NA`). When the covariate was in the
  longitudinal sub-model too,
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  said the patient’s risk was “predicted from the survival sub-model
  alone, given their covariates”, and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  that their prediction “uses their covariates alone”, and then returned
  `NA`; a warning now names the patients and the covariate, also in
  [`predictEventTime()`](https://wenhaoli18.github.io/BJM/reference/predictEventTime.md).
  [`predictEventTime()`](https://wenhaoli18.github.io/BJM/reference/predictEventTime.md)
  returned `NaN` and `Inf` for them, with the warning “no non-missing
  arguments to max”; it now returns `NA`.

- A covariate of a sub-model that is not a column of the prediction data
  gave “object ‘x’ not found” from deep inside the prediction; the error
  now names the column and the sub-model.

- [`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
  for an interval-censored fit took event type 0 as cause 1 whatever its
  coding; with a factor event type whose first level is not 0 it swapped
  the two causes. It now follows the event-type model’s coding, as for
  right-censored fits.

- An ordinal biomarker with a random slope
  ([`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md))
  could be fit far from the maximum of its likelihood, without a
  warning:
  [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) stops
  its optimizer, [`nlminb()`](https://rdrr.io/r/stats/nlminb.html),
  after 150 iterations, which such a fit can need several times over,
  and does not say so. On `pbc3`,
  `edema ~ age + year + I(exp(-years / 5))` with `~ year | id` stopped
  at a log-likelihood of -1051 instead of -991, with the random
  intercept’s standard deviation 1.05 instead of 2.31 and the
  coefficient of `I(exp(-years / 5))` 2.58 instead of 7.21. In
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)’s
  stochastic EM, where every fit stopped short, that coefficient came
  out as 3.48 instead of 6.85 and the random intercept’s variance as
  2.45 instead of 5.32. A fit that stops short is now redone from the
  fit with a random intercept alone, then continued for up to 2,000
  iterations, and one that still stops short warns; in the stochastic EM
  each fit first starts from the previous iteration’s. Fits that
  converged within `clmm()`’s 150 iterations are unchanged (in the
  stochastic EM to within 1e-4). The
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  fit above takes 40 seconds instead of 18, and the stochastic EM 270
  seconds instead of

  140. The inner updates’ warnings “Non finite negative log-likelihood”,
       which the line search set off and which did not change the fit,
       are no longer shown.

- An interval-censored survival sub-model
  ([`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md),
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md))
  failed with “‘from’ must be a finite number” when a subject’s event
  was at time 0 (`R = 0`, e.g. present at a first visit at time 0). Such
  a subject was never at risk; the error now says so.

- `transportBJM(method = "unlabeled")` required `survival_variable_all`
  and `survival_trans_function` even when the longitudinal sub-model has
  no transformed event-time columns; they can now be left out.

- When
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)’s
  exact EM stops at `max_iter`, its warning suggests a simpler
  `long_sub_random` also when two random effects are correlated beyond
  +/-0.99, which the covariance’s condition number, the only check
  before, misses when their variances are alike (999 for two equal
  variances correlated 0.998). With interval-censored event times the
  warning now gives the same suggestion.

- [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  with interval-censored event times and an ordinal biomarker (which
  uses `method = "sem"`) failed with “no applicable method for ‘fixef’
  applied to an object of class”clmm”“: the convergence trace now takes
  the ordinal model’s thresholds and coefficients.

- An interval-censored survival sub-model with `baseline = "piecewise"`
  and a [`strata()`](https://rdrr.io/pkg/survival/man/strata.html) term
  failed with “non-conformable arguments” when tied cut points gave one
  stratum fewer pieces than another; each stratum’s hazards are now read
  from their own parameters. The piecewise baseline also no longer
  requires `df + 1` distinct interval endpoints (tied cut points merge,
  so a fixed visit schedule just gives fewer pieces); the spline’s error
  for too few endpoints now suggests a smaller `df`.

- [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
  failed when drawn, with “Discrete value supplied to a continuous
  scale”, if its history panel (`bio_his`) showed a biomarker the
  patient was never measured on, which
  [`predict()`](https://rdrr.io/r/stats/predict.html) now handles
  (above);
  [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
  warned about [`max()`](https://rdrr.io/r/base/Extremes.html) there.
  Such a history is now left empty, and a missing value in it is
  skipped.

- Every prediction that integrates over the event time beyond the
  prediction time
  ([`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  and
  [`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md),
  [`predictEventTime()`](https://wenhaoli18.github.io/BJM/reference/predictEventTime.md),
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md),
  [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md),
  the interval-censored
  [`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
  measures) and the imputation of censored event times
  (`fitBJM(method = "sem")`,
  [`fitIntervalBJM()`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md))
  dropped the survival probability beyond the end of its grid. The grid
  ends where every patient’s conditional survival has fallen below 1e-4,
  but at most at 20 x the last follow-up time; when the extrapolated
  baseline hazard is flat, as after a short follow-up (e.g. a landmark
  model), much of the probability lies beyond that cap, and leaving it
  out shrank every denominator, despite the warning. With one year of
  `pbc3` follow-up (up to 64% of a patient’s conditional survival beyond
  the cap), the mean 1-year risk of patients without history came out as
  0.093, against 0.074 from the survival sub-model, which for them is
  the whole model. The grid now ends with one open cell holding the rest
  of the probability, `S(upper | x)`, with the sub-models evaluated at
  its lower edge. For a
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  fit, whose sub-models hold the event time at `event_time_cap`, that is
  exact (the integral beyond the cap is `f(Y | tau) S(tau)`, as
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)’s
  documentation says; the cap on the grid’s end is raised to where a
  backward-time term stops changing, `tau` plus the latest visit time,
  if that is later), and the risk no longer depends on where the grid
  ends (the same to 6 decimals with the cap at 20 or at 2000 x the
  follow-up). The warning is gone for such fits. Without an event-time
  cap the open cell is an approximation, and the warning now says so.
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  draws an event time in the open cell from the survival sub-model
  beyond it, and so reports the right share of event-free patients;
  [`predictEventTime()`](https://wenhaoli18.github.io/BJM/reference/predictEventTime.md)
  gives `Inf` for a quantile beyond the grid. When the grid ends before
  its cap, the open cell holds less than 1e-4 of the probability, and
  the stored reference outputs moved by less than 1e-10.

- `fitBJM(method = "em")` with an `event_time_cap` beyond the last
  follow-up time, or `event_time_cap = Inf`, dropped the probability of
  the event times between the last follow-up and the cap: a censored
  subject’s event time had cells only at the Breslow jumps (which end at
  the last follow-up) and at the cap, so that stretch was lost and the
  rest renormalized. With `Inf` (where the survival at the cap is 0)
  every censored subject was placed before the last follow-up, against
  the documentation, which says `Inf` uses the extrapolated event-time
  effect. The stretch now gets 10 cells of equal probability under the
  extrapolated baseline hazard (with `Inf`, out to where the conditional
  survival falls below 1e-4). In a simulation with a backward-time
  biomarker term (`I(exp(-(years - year) / 2))`, true effect 2;
  follow-up 4 years, most censored subjects surviving beyond it), the EM
  with `event_time_cap = Inf` estimated the effect at 1.36 and the
  visit-time slope at 0.03 (true 0.10); it now gives 1.95 and 0.13, as
  `method = "sem"` does (1.96 and 0.12). The default cap (the last
  follow-up) is not affected.

- [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)‘s
  `event_time_cap` now caps the backward time `u = T - s`, not `T`, in
  terms that use both the event time and `time_variable` (such as
  `I(exp(-(years - year) / 2))` or the terms of
  [`backwardTimeBasis()`](https://wenhaoli18.github.io/BJM/reference/backwardTimeBasis.md)):
  they are evaluated at `min(T - s, tau)` rather than `min(T, tau) - s`.
  Capping `T` placed every censored subject’s visit at time `s` at most
  `tau - s` before the event, so late visits of subjects who survive
  long beyond the follow-up looked close to their event. Terms in `T`
  alone (and interactions such as `year:years`) are still held at
  `min(T, tau)`. With backward-time terms a censored subject’s EM states
  now run up to `tau` plus its last visit time, so the survival
  sub-model’s extrapolated tail on `(tau, tau + s]` enters the fit and
  predictions within the follow-up. `method = "sem"` fills
  `min(T, s + tau)` when the formula uses the event time only through
  the backward time; when it also uses it directly, it keeps
  `min(T, tau)` for every term, with a message. The ordinal biomarkers’
  means now honor the cap too (they ignored it). In the simulation above
  (true visit-time slope 0.10, follow-up 4 years, 8 replications), the
  default cap estimated the slope at -0.07 and now at 0.13; from
  landmark 3 the calibration slope of the risk by year 3.5 went from
  1.84 to 0.90 and the AUC by year 6 from 0.73 to 0.81 (0.82 for the
  uncapped fit with the true tail). Risks by year 3.5 changed by less
  than 0.001 between the package’s tail and the true one. Beyond the
  follow-up the bias from the extrapolated baseline (-0.06 to -0.19 at
  years 6-12) is unchanged.

- [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
  with competing risks and the default `bio_i = NULL` (the risks without
  a biomarker) returned a plot that failed when drawn (“object
  ‘scale_prob’ not found”). Its help page said `NULL` draws the first
  biomarker; it draws the risks alone.

- [`summary()`](https://rdrr.io/r/base/summary.html) of a longitudinal
  sub-model with a single random effect (one biomarker with a random
  intercept only) failed when computing the correlations of the
  random-effects covariance.

- `imputeLongitudinal(method = "miwae"/"diffusion", history = TRUE)` no
  longer breaks down when some subjects were never measured for a
  biomarker. Their history features for it (a count of 0 and the overall
  mean as the level) were inputs the network had almost never seen while
  training, so it took the overall mean for the subject’s own level: in
  a simulation with half of the subjects never measured, the imputations
  were worse than a regression on the covariates (RMSE 1.6 times the
  best possible), their 95% intervals covered 55-65% of the true values,
  and the pooled event-time coefficient was biased by about 40% (95% CI
  coverage 0). The stand-in level is now the covariate prediction, and
  training swaps each row’s history features for a biomarker with that
  “never measured” version at random (at the share of rows from
  never-measured subjects, at least 10%), so the network learns to
  impute it from the covariates and the other biomarkers. In the same
  simulation the RMSE fell to 1.06 (MIWAE) and 1.10 (diffusion) times
  the best possible, coverage rose to 92% and 91%, and the event-time
  coefficient’s bias to 0.3% and 7%. The between-subject variance of
  that biomarker is still underestimated (its completions are drawn
  visit by visit, without a shared subject level); `method = "mixed"`
  does not have this problem. When every subject has some value of every
  biomarker, training makes no swaps, and the only change is the
  stand-in level at a subject’s single measurement of a biomarker.

- The event type (the response of `form_conditional_cr`) is now checked
  where it used to fail with an unrelated error, or not at all.
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  takes a 0/1 or `TRUE`/`FALSE` column or a two-level factor. A type
  coded 1/2, or as text, failed inside
  [`glm()`](https://rdrr.io/r/stats/glm.html) (“y values must be 0 \<= y
  \<= 1”), a three-level factor was silently fit as its first level
  against the other two, and an expression such as `I(type == 2)` made
  the predictions fail (“‘names’ attribute \[2\] must be the same length
  as the vector \[1\]”). These now stop with a message naming the column
  and its values.
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md),
  which sets each censored subject’s event type to 0 or 1, needs a 0/1
  or `TRUE`/`FALSE` type that is known for every subject with an event:
  a factor or a missing type failed with “starting random-effects
  covariance is not positive definite”.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md),
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  and the plots built on them failed with “contrasts apply only to
  factors” when the event type was a factor (which
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  allows) and also a covariate of a biomarker’s model. The predictions
  set the event type to 0 or 1; that is now the factor’s first or second
  level, and the predictions are those of the same model with the event
  type coded 0/1.

- [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
  drew the line at the end of follow-up of a patient whose event type is
  a factor in red for both event types, labelled “Event type2” and
  “Event type3”. The first level (as in
  [`glm()`](https://rdrr.io/r/stats/glm.html)) is now “Event type1”, in
  black.

- [`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
  and the IPCW measures of interval-censored data
  (`interval_method = "ipcw"`) kept a subject with an event at time t in
  the censoring risk set at t. With event and censoring times tied, the
  censoring distribution, and so the Brier score and the AUC, differed
  from those of
  [`riskRegression::Score()`](https://rdrr.io/pkg/riskRegression/man/Score.html)
  and `pec` (by up to 0.0017 in the Brier score and 0.0003 in the AUC
  with times rounded to 0.1). An event at t now comes before a censoring
  at t, as there, and the measures agree with
  [`riskRegression::Score()`](https://rdrr.io/pkg/riskRegression/man/Score.html)
  to 1e-15. Without ties nothing changes; on `pbc3`, with one tie, the
  censoring distribution moved by less than 3e-5.

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) of the sub-models
  and of
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  fits showed the formulas’ environment (`<environment: 0x...>`) when
  the model was fit inside a function.

- The package declares R \>= 3.5.0, but used
  [`str2lang()`](https://rdrr.io/r/base/parse.html) and `sQuote(q = )`,
  from R 3.6.0, in the event-time checks, frailty fits,
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  with stratified interval-censored models and an error message for
  unknown categories. The tests need testthat \>= 3.1.5
  (`expect_no_warning()`), now in `Suggests`, and used the native pipe
  (R \>= 4.1).

- An ordinal biomarker’s `long_sub_fixed` terms whose values depend on
  the other rows – orthogonal
  [`poly()`](https://rdrr.io/r/stats/poly.html),
  [`splines::ns()`](https://rdrr.io/r/splines/ns.html)/`bs()`,
  [`scale()`](https://rdrr.io/r/base/scale.html) – were recomputed from
  each patient’s rows at prediction and in the stochastic EM’s
  imputations, so the predictions were not the fitted model’s. With
  `splines::ns(year, df = 2)` for `edema` on `pbc3`,
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  stopped with an error (“all interior knots match left boundary knot”)
  when it imputed a censored patient measured only once, and a
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  fit to the patients with an event gave patient 2 a risk of 0.014
  instead of 0.070; `poly(age, 2)` failed outright (a patient has one
  age). They now keep the basis of the
  [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) fit, as
  a continuous biomarker’s terms keep `lme()`’s, in predictions, the
  imputations,
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  and the estimate of `Sigma_fit`, and
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  and [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  no longer warn about them (they still do in `long_sub_random`).

- [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a survival
  sub-model reported other standard errors for the event-type model than
  [`print()`](https://rdrr.io/r/base/print.html): they used the glm’s
  own, which for an event-type model that
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  refit to every subject treat the censored subjects’ weighted (EM) or
  imputed (SEM) event types as data, and with a
  [`cluster()`](https://rdrr.io/pkg/survival/man/cluster.html) term are
  not the robust ones.
  [`summary()`](https://rdrr.io/r/base/summary.html)‘s `glm_summary`
  (its coefficient table, `cov.scaled` and `cov.unscaled`) and the
  forest plot’s odds-ratio intervals now use the standard errors that
  [`print()`](https://rdrr.io/r/base/print.html) shows. With the
  competing-risks and plotting articles’ model on `pbc3`, the standard
  error of the event time’s coefficient is 0.089, where
  [`summary()`](https://rdrr.io/r/base/summary.html) gave 0.036, and the
  forest plot’s 95% interval for its odds ratio was 0.91-1.04 instead of
  0.82-1.16.

- The event-type model refit in
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)‘s
  EM (`fit$survival_fit_all$glm_fit`) held the weighted data, the
  weights and the code of [`glm()`](https://rdrr.io/r/stats/glm.html) in
  its call: with the articles’ model on `pbc3`,
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) of it printed about
  28,500 lines, and the fit serialized to 9.6 MB instead of 7.0 MB. Its
  call is now
  `glm(formula = ..., family = binomial, data = states, weights = weights)`.

- [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)’s
  time axis had breaks at 0, 1, …, 15 whatever the data: none after 15
  (a prediction at year 12 over 5 years had no tick beyond 15), and with
  times in months every tick fell in the first 15 months. The breaks now
  follow the data: one per unit over a range of 4 to 20 units (as
  before, for years) and round values otherwise.

- A stray `Rplots.pdf` (268 KB of plots from a local run) was committed
  at the package’s top level and so was in the source package. It is
  removed, and ignored from now on.

### Documentation

- Three figure descriptions (alt text) in the plotting and
  categorical-biomarkers articles quoted numbers that no longer matched
  their figures, e.g. a simulated median bilirubin of about 1.8 at year
  10 where the figure shows 1.55. They now match.

- [`?fitIntervalBJM`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
  and the interval-censoring article: the default complete-case fit is
  no longer described as mirroring the right-censored fit
  ([`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  uses the censored subjects there), and both warn that
  `include_right_censored = TRUE` can understate standard errors: in
  simulations where the biomarker was linear in the event time, the
  pooled standard error of the event-time coefficient was about half its
  empirical standard deviation, with no gain in precision.

- New article “Recurrent events in real data: colorectal cancer”: the
  recurrent-event model fit to `frailtypack`’s `colorectal` and
  `colorectalLongi` data (150 patients of the FFCD 2000-05 trial: new
  lesions, death and the tumor size), with predictions for held-out
  patients and a repeated 5-fold cross-validation against the survival
  sub-model alone, a landmark logistic regression and two frailty
  versions, for the next event and for the number of new lesions in a
  year (scripts in `simulations/colorectal-cv`). Its tumor size model
  includes `event_type`: without it, the biomarker could not tell a new
  lesion from a death, and the count prediction was much worse. The
  recurrent-events article now says to include it when a biomarker may
  differ by how an episode ends. The data stay in `frailtypack`, which
  the article needs (`Config/Needs/website`); BJM does not bundle them.

- The recurrent-events article fits its main example with
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md), so
  the biomarker model also uses the episodes still open at the end of
  follow-up, and predicts both the next event and the number of
  readmissions with [`predict()`](https://rdrr.io/r/stats/predict.html)
  (`type = "recurrent_count"`). So do the sections on a frailty (see
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  with a frailty, above), with
  [`updateFrailty()`](https://wenhaoli18.github.io/BJM/reference/updateFrailty.md)
  on the fit; their simulation results are now those of
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md). In
  the article’s simulated data, the gap’s effect on the biomarker now
  stops growing at 12 months, the longest follow-up:
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  takes the labs of an episode longer than any seen to end to look like
  those of one that ends at the last follow-up time, and the data now
  agree. The article’s outputs changed slightly.

- The competing-risks, categorical-biomarkers and missing-data articles
  and the nonlinear-terms vignette now fit with
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) and
  predict with [`predict()`](https://rdrr.io/r/stats/predict.html), so
  their models use the censored patients too, and they no longer show
  the warning about a longitudinal sub-model fit to the patients with an
  event only. The three articles enter the event time through
  `exp(-years / 5)`, as
  [`vignette("BJM-intro")`](https://wenhaoli18.github.io/BJM/articles/BJM-intro.md)
  does: with the censored patients in the fit, a term linear in `years`
  fits `pbc3` worse and underestimates the risk. In the competing-risks
  article, patient 2’s 3-year risk of death from year 5 is now 0.19,
  against 0.24 from the earlier events-only fit and 0.12 from
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  with `years` linear. The categorical-biomarkers article fits by
  stochastic EM, which
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  uses with an ordinal biomarker; its binary biomarker, `ascites`, is
  now fit with bilirubin only, as a model with two ordinal biomarkers
  takes over half an hour to fit. The missing-data article now starts
  with
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md),
  which needs no imputation, with simulations of its own
  (`simulations/missing-data`), one of them with values missing
  depending on another biomarker:
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md),
  which fits the biomarkers jointly, stays unbiased there, while a
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  fit does not, even after imputation.
  [`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md)
  treats the event time as a covariate, so the article’s imputation
  sections now apply to a
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  fit to the patients with an event.

- The plotting article, too, fits with
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md),
  the event time entering through `exp(-years / 5)`, and passes the fit
  to the plotting functions. Its diagnostics of the longitudinal
  sub-model are now those of the EM fit, censored subjects included, and
  its evaluation on held-out patients fits the training patients with
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md).
  Patient 2’s risk of death within 3 years of year 5 is now 0.19,
  against 0.24 from the earlier events-only fit, as in the
  competing-risks article.

- The digital-twins article, too, fits with
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md),
  the event time entering through `exp(-years / 5)`, and passes the fit
  to
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md),
  so the twins’ biomarker models use the censored patients too. Patient
  2’s twin built at year 1 now puts the risk of an event within 3 years
  at 0.016, against 0.038 from the earlier events-only fit, and the twin
  built at year 5 at 0.23, against 0.21. The virtual patients, whose
  event times come from the survival sub-model alone, are unchanged. The
  article’s list of what a twin assumes now says how
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  treats event times beyond the end of follow-up.

- The two interactive demos (`shiny/bjm-demo` and `shiny/bjm-twin`) also
  fit with
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md),
  the event time entering through `exp(-years / 5)`, and predict with
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  on the fit. In the prediction demo, patient 2’s risk of death or
  transplantation within 3 years of year 3 is now 9.5%, against 8.5%
  from the earlier events-only fit. In the twin demo, two pairs of
  labels shared an output ID. With some versions of shiny this stopped
  the page from loading; with others, one label of each pair stayed
  empty. Each label now has its own ID.

  The prediction demo now draws its risk curve with
  `predict(type = "event_time_distribution")`, in one call. The earlier
  curve, computed one horizon at a time, could dip slightly (by up to
  0.003); the new one never goes down. It is within 0.01 of the risk on
  a fine integration grid, where the earlier one could be off by 0.02
  for a high-risk patient.

  In both demos, the time sliders now stop before the end of follow-up
  in `pbc3` (14.3 years). Before, a twin built past it, from an uploaded
  patient’s later visits, stopped with an error. When the prediction
  window goes past the end of follow-up, the prediction demo says that
  its predictions after it are extrapolated.

- The reference index on the package website starts with
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) and
  [`predict()`](https://rdrr.io/r/stats/predict.html), then the
  sub-models and the lower-level prediction functions.

- Fewer topics in the help index, the PDF manual and the website’s
  reference index: the
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods of
  fitted sub-models,
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  and
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md);
  [`fitIntervalBJM()`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md),
  which
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  calls for an interval-censored outcome;
  [`checkBandcountConvergence()`](https://wenhaoli18.github.io/BJM/reference/checkBandcountConvergence.md),
  as the bandcounts are tuned automatically;
  [`observedLongLogLik()`](https://wenhaoli18.github.io/BJM/reference/observedLongLogLik.md),
  as a
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fit
  has `$loglik`;
  [`survivalTrans()`](https://wenhaoli18.github.io/BJM/reference/survivalTrans.md),
  as the event time is best transformed in the formula; and
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md),
  [`predictEventTime()`](https://wenhaoli18.github.io/BJM/reference/predictEventTime.md)
  and
  [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md),
  which [`predict()`](https://rdrr.io/r/stats/predict.html) calls, and
  whose options [`predict()`](https://rdrr.io/r/stats/predict.html)’s
  help page now lists. All remain exported with their help pages (e.g.
  [`?plot.longitudinalSub.BJM`](https://wenhaoli18.github.io/BJM/reference/plot.longitudinalSub.BJM.md),
  [`?fitIntervalBJM`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)),
  linked from the pages of the functions they go with. The
  interval-censoring article now calls
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md);
  the plotting and digital-twins articles no longer pass event-time
  transformations their formulas do not use; the README, the intro
  vignette and the nonlinear-terms vignette describe transforming the
  event time in the formula. Their results are unchanged.

- [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)’s
  help now describes what a patient-level frailty does to it, as
  simulations showed it – the fitted episode effect absorbs the
  selection of frail patients into later episodes, and the expected
  counts come out too extreme, rather than too narrow – and how to model
  it
  ([`updateFrailty()`](https://wenhaoli18.github.io/BJM/reference/updateFrailty.md),
  above). The recurrent-events article has a new section comparing the
  frailty with putting the observed gap history (first-episode
  indicator, mean log gap) among the survival sub-model’s covariates,
  with simulation results.

- Help pages that give a percentage
  (e.g. [`cifPlot()`](https://wenhaoli18.github.io/BJM/reference/cifPlot.md)’s
  `conf_int`,
  [`calibrationPlot()`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md),
  [`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md),
  [`predictEventTime()`](https://wenhaoli18.github.io/BJM/reference/predictEventTime.md),
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)) no
  longer lose the rest of the line after the `%` sign.

- [`?fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md): an
  EM fit’s `trace` has the log-likelihood at the start and after each
  accelerated (SQUAREM) step, of two or three EM iterations, not one
  value per iteration (`settings$iterations` counts the iterations), and
  `tol` is the relative change over such a step.

## BJM 0.3.1

CRAN release: 2026-11-07

- Tests that refit the same model twice now compare the fits with a
  numerical tolerance rather than requiring them to be identical, since
  some BLAS/LAPACK builds (Intel MKL on CRAN’s additional checks) give
  results that differ in the last digits. The comparisons leave out
  [`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html)’s `apVar` (a
  finite-difference approximation that BJM does not use, and that such
  last-digit differences can change by tens of percent). No change to
  the package code.

## BJM 0.3.0

CRAN release: 2026-10-31

### Breaking changes

- `dynamicPrediction()` has been renamed to
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  to read as a verb-first pair with the new
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  (below) rather than as one specifically-named function alongside a
  generically-named one. Existing code that calls `dynamicPrediction()`
  positionally or by name needs to switch to
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md);
  the argument list, return value, and `"predictRisk.BJM"` (formerly
  `"dynamicPrediction.BJM"`) class are otherwise unchanged.
  [`checkBandcountConvergence()`](https://wenhaoli18.github.io/BJM/reference/checkBandcountConvergence.md)’s
  `predict_fun` argument accepts `predictRisk` in place of the old
  `dynamicPrediction`.
- The objects returned by
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  are now classed `"predictLongitudinal.BJM"` (one biomarker) and
  `"predictLongitudinalAll.BJM"` (several biomarkers), formerly
  `"dynamicPredictionBio.BJM"` and `"dynamicPredictionBioAll.BJM"`, so
  the class names match the exported function rather than the internal
  helper behind it. Code that checks
  `inherits(x, "dynamicPredictionBio.BJM")` (or the `All` variant) needs
  to switch to the new names; the object contents and the
  [`print()`](https://rdrr.io/r/base/print.html)/[`summary()`](https://rdrr.io/r/base/summary.html)
  output are unchanged.
- [`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md)
  is no longer exported:
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  replaces it, with the same arguments
  (`predictLongitudinal(bio_i = 1, ...)` predicts one biomarker, as
  `dynamicPredictionBio(bio_i = 1, ...)` did).
- `printBJM()` is no longer exported. Print the two sub-model fits
  separately instead: `print(long_fit_all)` and
  `print(survival_fit_all)` (or just type their names at the console).

### New features

- New
  [`buildRecurrentEpisodes()`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md)
  – **experimental** – extends the backward joint model to *recurrent*
  events by a gap-time (renewal) reformulation. It cuts each subject’s
  history into episodes, with the clock restarting at 0
  (`restart_variable` starts an episode at a discharge rather than at
  the readmission, and `lookback` keeps labs from the stay before it as
  negative `time_in_episode`), and re-clocks the longitudinal
  measurements, so the result goes straight into
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)/[`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)/
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  – none of which changed – to predict whether a subject’s *next* event
  within a horizon is a recurrence or a terminal event. An episode that
  has not ended has `gap = NA`, which
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  reads as “still at risk”. Fit the biomarker model with its random
  effects grouped by `episode_id`, not by patient (see
  [`?buildRecurrentEpisodes`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md)).
  A death, or the end of follow-up, during a hospital stay ends the
  subject’s episodes at the readmission (a death in hospital is not an
  out-of-hospital terminal event). Covariates that change over time are
  recorded on each row at the start of that row’s episode, not at the
  event.

  This extension is unpublished and has been checked only in simulation
  studies, kept outside the package, not on real data. When the data are
  built the BJM way (the biomarker’s trajectory follows from the event
  time), BJM was calibrated and discriminated better than a logistic
  regression on the last lab value (AUC for a readmission / a death
  within 30 days 0.81 / 0.79 against 0.77 / 0.77). When instead the
  biomarker’s current level drives the risk, it matched that regression
  but did not beat it (0.75 / 0.73 against 0.75 / 0.75), and only with
  random effects grouped by episode (grouped by patient: 0.65 / 0.62). A
  patient-level frailty that the survival sub-model does not have
  weakens the predictions and biases its Cox coefficients (age and sex
  attenuated by about 28%, the episode-number effect inflated by about
  as much); without one, the sub-model estimates were unbiased in the
  cases simulated. A joint frailty model from `frailtypack` that uses
  event history but no biomarker discriminated much worse (AUC
  0.55-0.61).

- New
  [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
  – **experimental** – predicts the *number* of recurrences in a window,
  and the chance of dying in it, for patients fit with
  [`buildRecurrentEpisodes()`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md),
  by Monte Carlo: each patient is simulated forward episode by episode
  with
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md).
  The current episode is drawn given the patient’s biomarkers (the
  distribution
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  integrates); later episodes are drawn from the model given the
  covariates and an advanced episode counter (not beyond the largest
  value in the data the survival sub-model was fit on), with stay
  lengths resampled from data you supply. Like
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  it takes one data frame for all biomarkers or a list with one per
  biomarker. Only the first step uses the biomarkers, so a patient-level
  tendency to recur that is not in the covariates is not carried
  forward. In simulation studies kept outside the package, expected
  counts were within about 5% of the truth when the data were built the
  BJM way and about 10% too high when the biomarker’s current level
  drives the risk (1.82 against 1.65); patients were ranked better than
  by a Poisson regression on the last lab value in the first case
  (Spearman 0.34 against 0.30) and as well in the second (0.39 against
  0.40). The absolute discrimination is modest (“at least 2
  recurrences”: AUC about 0.64-0.70), and the simulated processes are
  not calibrated to any real disease.

- Interval-censored event times – **experimental**.
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  now accepts `Surv(L, R, type = "interval2")` outcomes (event known
  only to lie in `(L, R]`, e.g. between two clinic visits) and fits them
  with a proportional hazards model by maximum likelihood (new arguments
  `event_time`, `baseline` and `df`). The baseline is by default a
  Royston-Parmar spline for the log cumulative hazard in log time
  (`baseline = "spline"`, `df = 3`); a piecewise-constant hazard
  (`baseline = "piecewise"`) is also available, but in simulations its
  flat hazard within each visit interval biased the imputed event times,
  and so
  [`fitIntervalBJM()`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)’s
  longitudinal fit, when the true hazard was increasing. Because no
  event time is known exactly, the longitudinal sub-model `f(Y | T)`
  cannot be fit on the observed events as it is for right-censored data;
  the new
  [`fitIntervalBJM()`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
  fills `T` in by stochastic EM and multiple imputation, drawing each
  subject’s `T` from `f(Y | T) f(T)` on `(L, R]` – the same conditional
  density dynamic prediction already evaluates – and pools the resulting
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  fits with
  [`poolLongitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/poolLongitudinalSub.md).
  Its `survival_fit_all` and `long_fit_all` plug into
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  and
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  unchanged. A
  [`strata()`](https://rdrr.io/pkg/survival/man/strata.html) term gives
  each stratum its own baseline hazard, as in a stratified Cox model.
  Competing risks are supported with the event type taken as known once
  the event is detected: `fitIntervalBJM(form_conditional_cr = )` draws
  `T` from `f(Y | T, D) P(D | T) f(T)` and refits the event-type model,
  which uses `T`, on every draw.
  [`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
  evaluates interval-censored fits with the landmark AUC and Brier score
  of Yang, Rizopoulos, Newcomb and Erler (2026, Biometrical Journal
  68:e70108), by default with model-based case and control probabilities
  (`interval_method = "model"`), or by IPCW over the subjects whose
  status in the window is certain (`"ipcw"`). In simulations the IPCW
  Brier score was far too low when visits were sparse (about 0.03
  instead of 0.13, with visits every 1-3 years), while the model-based
  measures stayed within about 0.003 of the truth, also with a
  misspecified survival sub-model;
  [`calibrationPlot()`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md)
  estimates each risk group’s observed risk nonparametrically from the
  intervals (Turnbull-type, left-truncated at the last visit; Hudgens,
  Satten and Longini, 2001, with competing risks). Because an event is
  only detected at a visit,
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  condition an interval-censored prediction on being event-free at each
  patient’s last visit rather than at `prediction_time`, and
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  also returns `prob_undetected_1` (and, with competing risks,
  `prob_undetected_2`), the probability that the event already happened
  in between;
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  requires `prediction_time` to be the last visit.
  [`print()`](https://rdrr.io/r/base/print.html) of an interval-censored
  fit reports how many events fell before the subject’s first visit,
  where the baseline hazard is extrapolated rather than estimated (see
  [`?survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)).
  Right-censored fits are unaffected: every prediction helper now reads
  the survival model through internal accessors, and a new reference
  test checks their output is unchanged to 1e-12.

- New
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  draws complete futures from the fitted backward joint model – an event
  time, an event type under competing risks, and every biomarker’s
  values at chosen times – conditional on a patient’s history up to
  `prediction_time`, by sampling the event time from its posterior, the
  random effects from theirs, and the biomarkers given both. A patient
  with no biomarker measurements is drawn from their baseline covariates
  alone, as a synthetic patient. Ordinal biomarkers of a Gaussian-copula
  fit are supported. Event times past the last follow-up time are
  reported as event-free through `max_event_time` (by default that time)
  rather than extrapolated. Covariates are carried forward from the
  patient’s last row, or follow a path given in `future_covariates`
  (e.g. ascites from year 6 on). The draws agree with
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  within Monte Carlo error.

- New [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
  for
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  results draws the simulated biomarker trajectories (sampled paths,
  median and interval band, and the history conditioned on; category
  shares for an ordinal biomarker) or the cumulative incidence of each
  event type from the drawn event times.

- New
  [`spaghettiPlot()`](https://wenhaoli18.github.io/BJM/reference/BJM-deprecated.md)
  draws each subject’s observed biomarker trajectory, optionally colored
  by eventual outcome with a smoothed mean per group, and with
  `align = "event"` plots against the time remaining until the event
  (`survival time - time`, so the event is at 0), matching the backward
  model’s view of the biomarker.

- New
  [`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
  evaluates the dynamic risk predictions at a set of landmark times: at
  each landmark it predicts every event-free subject’s risk from their
  history so far with
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and plots the time-dependent AUC and Brier score of that risk over the
  prediction window, with inverse probability of censoring weighting,
  separately per event type under competing risks. Pass held-out data to
  estimate out-of-sample performance.

- New
  [`calibrationPlot()`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md)
  checks whether the predicted risks are numerically right: at each
  landmark it groups the event-free subjects by predicted risk (deciles
  by default) and plots each group’s mean predicted risk against its
  observed risk in the window (one minus Kaplan–Meier, or the
  Aalen–Johansen cumulative incidence per event type under competing
  risks), with 95% confidence intervals and the diagonal for reference.

- New [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods
  for fitted and predicted objects, each returning a `ggplot`:
  `plot(long_fit_all)` draws residual, Q-Q and random-effect diagnostics
  per biomarker (`which = "residuals"`, `"qq"`, `"ranef"`) and a heat
  map of the random-effects correlation across biomarkers
  (`which = "corr"`); `plot(survival_fit_all)` draws a forest plot of
  the hazard ratios (and the competing-risks odds ratios) or, with
  `which = "basehaz"`, the baseline cumulative hazard; and
  `plot(predictLongitudinal(...))` draws each patient’s predicted
  biomarker density with the point prediction marked (category
  probabilities for an ordinal biomarker).

- New
  [`cifPlot()`](https://wenhaoli18.github.io/BJM/reference/cifPlot.md)
  plots the Aalen–Johansen cumulative incidence of each event type (one
  minus Kaplan–Meier for a single event type), with pointwise confidence
  bands and optional stratification by a subject-level group. It accepts
  long-format data and either a numeric censoring code or
  `censor_value = NA` (as in `pbc3$status4`).

- New
  [`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md)
  fills in missing longitudinal biomarker values before
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  runs, assuming they are missing at random. By default
  (`method = "mixed"`) it draws each subject’s missing values from the
  multivariate linear mixed model
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  fits, given all of the subject’s observed visits and biomarkers, with
  the model’s parameters drawn from their approximate posterior for each
  completion (proper multiple imputation); it needs no extra package.
  `method = "miwae"` (a MIWAE variational autoencoder; Mattei &
  Frellsen, 2019) and `method = "diffusion"` (a conditional diffusion
  model as in CSDI; Tashiro et al., 2021) use the optional `torch`
  package instead; `history = TRUE` gives them a summary of the
  subject’s other visits. The completed data go straight into
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
  and `diagnostics` compares the imputed values with the observed ones
  and a regression baseline.

  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  fits each biomarker’s mixed model by maximum likelihood on all of its
  observed values, which is already valid when values are missing at
  random; only `Sigma_fit` is estimated from the subjects with some
  value of every biomarker. In simulations on `pbc3` (20 random
  deletions per setting, see the “Missing data imputation” article), no
  method made the predictions closer to the complete-data ones when
  visits were missing values at random; with half of the subjects never
  measured for a biomarker, multiple imputation with `"mixed"` was
  slightly closer (in 15 of 20 deletions). `"mixed"` was the only method
  that kept the random-effects variances and the event-time coefficients
  unbiased: the deep generative methods shrank the variation between
  subjects, and with `history = TRUE` biased the event-time
  coefficients.

- New
  [`poolLongitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/poolLongitudinalSub.md)
  combines
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  fits across the multiple completed datasets returned by
  `imputeLongitudinal(..., impute = "multiple")`, using Rubin’s rules
  (Rubin, 1987) with the Barnard & Rubin

  1999. small-sample degrees-of-freedom adjustment. `impute = "single"`
        (the default) fills `data_fit_all` with the across-draw mean of
        the generative model’s completions and returns one completed
        dataset – fast, but fitting
        [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
        on it treats every imputed value as if it had been observed, so
        the resulting standard errors do not reflect the uncertainty
        from not actually knowing the missing values. Fitting
        [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
        once per completion in `data_fit_all_list`
        (`impute = "multiple"`) and combining the fixed-effect estimates
        with
        [`poolLongitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/poolLongitudinalSub.md)
        instead propagates that uncertainty into the pooled standard
        errors, degrees of freedom, and p-values, and reports a
        fraction-of-missing-information (`fmi`) per coefficient so it is
        visible which estimates were affected most by the missingness.
        [`print()`](https://rdrr.io/r/base/print.html)-ing the result
        shows a coefficient table per biomarker alongside the FMI
        values.

- [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  now accepts categorical (binary/ordinal) biomarkers alongside
  continuous ones, via a Gaussian-copula extension. Every biomarker’s
  type – `"continuous"` or `"ordinal"` – is auto-detected from whether
  its response column in `data_fit_all` is a factor, or can be set
  explicitly with the new `biomarker_type` argument (which always takes
  priority over auto-detection when supplied). If every biomarker is
  continuous, fitting is completely unchanged: this is the same
  [`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html)-based code path
  as before, byte-for-byte. If at least one biomarker is ordinal, it is
  instead fit as a probit cumulative link mixed model via
  [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html)
  (requiring the optional `ordinal` package, listed in `Suggests`, not
  `Imports`), representing each observed category as an interval on an
  underlying continuous latent Gaussian score – mathematically the same
  object as a Gaussian copula linking a discrete margin to the model’s
  other (continuous or latent) margins. The shared random-effects
  covariance matrix across every biomarker, continuous and ordinal
  alike, is then re-estimated jointly by an ECM
  (Expectation-Conditional-Maximization) algorithm: one new “inner”
  E-step imputes each ordinal observation’s latent score (its
  truncated-normal conditional mean given the fitted thresholds and
  current random-effect prediction) before the existing “outer”
  E-step/M-step – unchanged from
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)’s
  original EM – re-estimates the covariance matrix. This
  inner-imputation step is a deterministic moment-matching plug-in (not
  a full Bayesian/MCEM draw), a documented v1 simplification.
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  now also works directly on a fitted mixed-type model: its internal
  conditional-density calculation dispatches to a Gaussian-copula-aware
  variant
  ([`conditionalYTCopula()`](https://wenhaoli18.github.io/BJM/reference/conditionalYTCopula.md)/
  [`conditionalYDTCopula()`](https://wenhaoli18.github.io/BJM/reference/conditionalYDTCopula.md),
  internal, not exported) whenever `long_fit_all$biomarker_type` records
  at least one ordinal marker. Given a patient’s observed continuous
  values and observed ordinal categories, this variant factors the joint
  density as the exact multivariate-normal density of the continuous
  sub-vector times the multivariate-normal box probability
  ([`mvtnorm::pmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/pmvnorm.html))
  of the ordinal latent scores falling in their category-implied
  intervals, evaluated at the ordinal block’s distribution conditional
  on the continuous observations (standard multivariate-normal
  conditioning). For an all-continuous fit (`biomarker_type` is `NULL`),
  dispatch falls through unchanged to the original
  [`conditionalYT()`](https://wenhaoli18.github.io/BJM/reference/conditionalYT.md)/[`conditionalYDT()`](https://wenhaoli18.github.io/BJM/reference/conditionalYDT.md),
  so no existing
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  behavior is affected.
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  (predicting a future biomarker *value*, rather than event risk) now
  also dispatches to copula-aware variants the same way – both its own
  conditional-density denominator
  ([`conditionalYTCopula()`](https://wenhaoli18.github.io/BJM/reference/conditionalYTCopula.md)/
  [`conditionalYDTCopula()`](https://wenhaoli18.github.io/BJM/reference/conditionalYDTCopula.md),
  shared with
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md))
  and new
  [`conditionalYTBioCopula()`](https://wenhaoli18.github.io/BJM/reference/conditionalYTBioCopula.md)/[`conditionalYDTBioCopula()`](https://wenhaoli18.github.io/BJM/reference/conditionalYDTBioCopula.md)
  numerators (internal, not exported) – when predicting either a
  continuous **or an ordinal** biomarker from a mixed-type fit; the
  other jointly-fit biomarkers may freely be continuous or ordinal
  either way. Predicting the future *category* of an ordinal biomarker
  needs no separate code path:
  [`conditionalYTBioCopula()`](https://wenhaoli18.github.io/BJM/reference/conditionalYTBioCopula.md)/[`conditionalYDTBioCopula()`](https://wenhaoli18.github.io/BJM/reference/conditionalYDTBioCopula.md)
  already bracket the candidate category’s row between its
  cumulative-link thresholds via the same `biomarker_type`-driven
  machinery used for every other ordinal row in the joint density, and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  represents an ordinal `bio_i`’s `Y_all`/`Y_predict` as integer
  category codes (`1:K`, in threshold order) rather than a numeric grid,
  with `Y_all` carrying a `"category_labels"` attribute giving the
  matching level names; `Y_density` is then that category’s predicted
  probability rather than a density. `bandcount3` (the candidate-grid
  resolution) does not apply to an ordinal `bio_i`, whose grid is fixed
  at its category count, and is ignored in that case.

- New
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  is now the single entry point for predicting future biomarker
  value(s), replacing the two previously separate functions
  [`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md)/[`dynamicPredictionBioAll()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBioAll.md)
  (now internal, un-exported helpers behind it – direct calls to either
  from existing scripts will need to switch to
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)).
  Pass a `bio_i` naming exactly **one** biomarker to predict just that
  one, which returns a single `predictLongitudinal.BJM` object; pass
  `bio_i` naming **more than one** biomarker, or leave it at the default
  `NULL` (meaning every biomarker in `long_fit_all`), to predict several
  at once, which instead returns a named list of such objects (one per
  biomarker, named by that biomarker’s response variable, classed
  `predictLongitudinalAll.BJM`) and computes the bio_i-*independent*
  pipeline stages (restricting to at-risk patients, the survival-side
  integration grid, and the denominator conditional density) only
  **once**, reusing it across every requested biomarker instead of
  recomputing it once per biomarker – redundant work that is especially
  costly under the Gaussian-copula path above, where that denominator
  involves
  [`mvtnorm::pmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/pmvnorm.html)
  Monte-Carlo evaluations. `bio_i` may name continuous and/or ordinal
  biomarkers, in any combination. `bandcount2` (the shared survival
  grid) is auto-tuned once, from a single representative biomarker, when
  left at its default `"auto"`, for the multi-biomarker case;
  `bandcount3` (each biomarker’s own candidate-value grid) is then
  auto-tuned separately per biomarker, reusing the already-computed
  shared stage rather than rebuilding it on every doubling round –
  except for any ordinal biomarker, whose candidate grid is fixed at its
  category count rather than controlled by `bandcount3`, so tuning is
  skipped for it and the returned `"bandcount3"` attribute records `NA`
  for that biomarker.
  [`checkBandcountConvergence()`](https://wenhaoli18.github.io/BJM/reference/checkBandcountConvergence.md)’s
  `predict_fun` argument now accepts `predictLongitudinal` (in place of
  the now-internal `dynamicPredictionBio`) for the single-biomarker
  case.

- [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  now builds a continuous biomarker’s candidate-value grid (`Y_all`) in
  two passes: a cheap coarse pass (step = the biomarker’s residual SD)
  over the old wide range finds where any patient’s predictive density
  is not negligible, and the `bandcount3` points are then placed there
  only. The grid used to span a fixed 5 times the observed range on
  either side, so most points (about 90% in a simulated example) fell
  where every density was practically 0. The same `bandcount3` now gives
  a 2-5 times finer grid, and the `"auto"` starting value of
  `bandcount3` was lowered from 300 to 100. `Y_all` is still a single
  grid shared by all patients predicted, so the returned structure is
  unchanged.

### Performance

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  evaluate each patient’s joint longitudinal density much faster when
  there are many biomarkers or many visits. The patient’s covariance
  (random effects plus residual error, across all biomarkers) is now
  factored once per patient instead of at every survival-time grid
  point, and when the patient has at least three observations per random
  effect it is factored through the Woodbury identity, so the full
  observations-by-observations matrix is never formed or inverted. The
  predictions are unchanged up to floating-point rounding (relative
  differences around 1e-14 on `pbc3`).
- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md),
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  and everything built on them
  ([`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md),
  [`calibrationPlot()`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md),
  [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md),
  [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md),
  `"auto"` bandcounts) are 10-40 times faster for continuous biomarkers.
  The longitudinal means at all integration grid points are now computed
  with one design matrix per biomarker, instead of one per patient and
  grid point, whose fixed overhead dominated the run time. For 245
  `pbc3` patients,
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  with `"auto"` bandcounts takes 1.9 s instead of 29 s; the
  [`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
  example takes 2.8 s instead of 76 s. With an ordinal biomarker the
  gain is about 3-fold, the rest being the Gaussian box probabilities.
  The results are identical to before.
- With an ordinal biomarker, the probability of a patient’s observed
  categories is computed by adaptive Gauss-Hermite quadrature over the
  ordinal random effect when there is one (e.g. one ordinal biomarker
  with a random intercept), instead of by
  [`mvtnorm::pmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/pmvnorm.html)’s
  Monte Carlo algorithm. Given that random effect the ordinal latent
  scores are independent, so the probability is a one-dimensional
  integral. Predictions are 5-15 times faster
  ([`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  for all biomarkers of a `pbc3` model with edema: 7 s instead of 109
  s), exact (relative error below 1e-5, against about 1e-4 before) and
  the same on every run, without
  [`set.seed()`](https://rdrr.io/r/base/Random.html); they differ from
  before only by the old Monte Carlo error. With two or more ordinal
  random effects `pmvnorm()` is still used, and those results are
  unchanged: a quadrature grid accurate enough there was no faster.
- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  gain `n_cores`: with an ordinal biomarker, whose cost is per patient,
  the patients are spread over that many cores
  ([`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html),
  so on Linux and macOS). With three ordinal random effects, a risk
  prediction for 245 `pbc3` patients took 21 s on 6 cores instead of
  100 s. Each patient’s Monte Carlo draws (used with two or more ordinal
  random effects) now use a fixed seed derived from the patient’s id, so
  the results are the same for any `n_cores`, on every run and without
  [`set.seed()`](https://rdrr.io/r/base/Random.html), and the caller’s
  random-number state is left unchanged; they differ from before only by
  the Monte Carlo error.
- [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  for a continuous biomarker, in a model with two or more ordinal random
  effects, is 5-6 times faster: the Monte Carlo box probability of the
  ordinal categories, needed for every candidate value of the biomarker
  at every grid point, is computed at 15 candidate values and
  spline-interpolated in between (the candidate value only shifts the
  ordinal scores’ conditional mean, so it is smooth); the continuous
  biomarkers’ density is still computed at every value. With three
  ordinal random effects, six `pbc3` patients took 42 s instead of 261 s
  on 6 cores, and the predictions differed from before by no more than
  the Monte Carlo error itself (about 1e-4). Risk predictions, ordinal
  predictions and models with one ordinal random effect are unchanged.

### Bug fixes

- [`print()`](https://rdrr.io/r/base/print.html) of a
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  fit with competing risks counted the event type coded 1 as “cause 1”,
  the opposite of
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  whose `risk_prob_1` (“Cause 1 Risk”) is the type coded 0. Cause 1 is
  now the type coded 0 (the first level of a factor) everywhere, and the
  printed counts name the variable and value (e.g. `status4 = 0`).

- [`print()`](https://rdrr.io/r/base/print.html) of a
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  result for an ordinal biomarker shows the predicted probability of
  each category and the most likely one. It used to show a mean, SD and
  interval of the category codes, which mean nothing for categories.

- [`print()`](https://rdrr.io/r/base/print.html) of a
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  result for several biomarkers prints each one under its name. It used
  to print the raw list, with its internal attributes.

- [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  works when `data_predict_all` is a list of data frames with different
  columns (one per biomarker). It used to build every biomarker’s
  simulated rows from the first data frame, and failed when a
  biomarker’s response column was only in its own.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  predicts a patient without any biomarker measurement up to
  `prediction_time` (biomarker values all `NA`, or a `prediction_time`
  before the first visit) from the survival sub-model alone, given the
  covariates in the patient’s earliest row: with no longitudinal history
  the backward joint model reduces to it. A warning names these
  patients, and the other patients’ predictions are unchanged. Such a
  patient used to be left out with a warning, or, alone, give an error.

- [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  and
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  stop with a clear error when `data_predict_all` has no row at or
  before `prediction_time`, and
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  when it has no row at all. They used to fail later with “replacement
  has 1 row, data has 0”.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  and
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  check `survival_trans_function` against the transformed event-time
  columns the longitudinal sub-model was fit on, and stop on a mismatch,
  naming the column and the function it matches instead (e.g. two
  functions in the wrong order). Such a mismatch used to give different
  predictions silently (a risk of 0.37 instead of 0.21 in a `pbc3`
  example).

- The longitudinal sub-model may now use the event time only through its
  transformations (`survival_variable_all`), e.g. a spline basis,
  without the event time itself; it used to be refused.

- [`fitIntervalBJM()`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
  results print as a short summary (imputation settings, hazard ratios,
  pooled fixed effects with their fraction of missing information)
  instead of every component (about 340 lines), and keep their iteration
  settings in `settings`.

- [`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
  and
  [`calibrationPlot()`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md)
  document that fixed `bandcount1`/`bandcount2`, chosen once with
  [`checkBandcountConvergence()`](https://wenhaoli18.github.io/BJM/reference/checkBandcountConvergence.md),
  are much faster than `"auto"` for a whole cohort.

- [`cmtPlot()`](https://wenhaoli18.github.io/BJM/reference/cmtPlot.md)
  now draws what it describes, on any time scale:

  - without competing risks, the new `status_variable` (the event
    indicator) restricts it to patients with an event. It used to select
    by survival time alone, so censored patients entered the trajectory
    “of the patients whose event happened around `condi_time2event`” (6
    of 23 in the `pbc3` example); without `status_variable` it now warns
    about this;
  - the time axis shows `time_variable` itself, in the data’s units and
    labelled with its name; it showed the point number (1 to 61 for the
    example’s 5 years in months) labelled “Follow-up time”;
  - an interval without a measurement is left out. It was filled with
    the previous interval’s mean (34 of the example’s 61 months), and
    the fitted line and its confidence band treated those copies as
    data;
  - the window of event times is the new `event_window` (default 1, as
    before, in the data’s units), and the intervals start at the first
    measurement: both used to assume the data were in years.

- [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
  marks the end of a subject’s follow-up by what it was: a solid line
  for an observed event (coloured by event type with competing risks)
  and a dashed grey line for a censoring, named in an “End of follow-up”
  legend. It used to draw the same unlabelled red line at a censoring
  time as at an event time, so a censored subject looked as if they had
  had the event.

- The baseline plot of an interval-censored fit
  (`plot(<survivalSub>, which = "basehaz")`) labels its time axis with
  the event-time variable instead of `L`, the lower end of the interval.

- [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
  and
  [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
  label the risk axis only within \[0, 1\]; where the biomarker went
  below 0 it showed negative “probabilities”. For an ordinal biomarker
  both label the biomarker axis with its categories, and
  [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
  draws its prediction as each category’s probability (points sized by
  it) instead of quantile bands, which a handful of categories turned
  into overlapping blocks.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  result leaves out the value grid’s empty tails, and the baseline plot
  of `plot(<survivalSub>, which = "basehaz")` says that it is for all
  covariates at 0.
  [`cmtPlot()`](https://wenhaoli18.github.io/BJM/reference/cmtPlot.md)
  no longer prints a
  [`geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html)
  formula message.

- `imputeLongitudinal(method = "diffusion")` is now a conditional
  diffusion model trained as in CSDI (Tashiro et al., 2021): each
  training row’s observed entries are split at random into targets and
  conditions, the network denoises the targets given the conditions’
  values, and missing cells are imputed conditional on all the row’s
  observed values. The earlier sampler did not give the network the
  other observed values, so it made little use of the row’s other
  biomarkers: in a simulation its imputations had an RMSE of 0.55
  against 0.35 now (MIWAE: 0.35; best possible: 0.31), a spread between
  draws of 0.46 against 0.29 now (true residual SD 0.30), and the pooled
  time slope after imputation was 0.374 against 0.396 now (0.401 with no
  missing data). Training now uses mini-batches of 128 rows, so `epochs`
  counts passes over the data.

- `imputeLongitudinal(method = "miwae")` draws every completion from its
  own importance-sampling pass, so multiple imputations are independent
  draws as documented (they resampled one shared set of latent samples).

- [`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md)
  gives an error for repeated (id, time) rows in a biomarker’s data,
  which it aligns rows across biomarkers by. Its documentation now says
  that it returns a list of data frames that keep only the columns each
  biomarker’s model uses, and that many more epochs than the default can
  overfit and make the imputations vary too little.

- The EM that estimates the joint random-effects covariance `Sigma_fit`
  of continuous biomarkers is accelerated by SQUAREM and reuses the
  parts that do not change between iterations;
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  is 3 to 7 times faster, and no longer runs into the 1000-iteration cap
  (with a warning) on ordinary data. The estimates move only within the
  convergence tolerance.

- [`fitIntervalBJM()`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
  leaves out, with a message, the longitudinal measurements of a subject
  with a detected event taken after the last visit without the event
  (`L`), i.e. at the detecting visit `R` or later. They follow the
  event, which the backward model `f(Y | T)` does not describe; kept in,
  they biased the longitudinal sub-model whenever a biomarker changes
  after the event (in a simulation with a shift of 1 at the event, the
  time trend 0.45 against 0.30 and the event-time effect -0.26 against
  -0.20; now 0.30 and -0.20).

- An interval-censored survival sub-model’s baseline cumulative hazard
  now continues beyond the last interval endpoint as the fitted model
  does: as a Weibull with the shape of the Weibull (`df = 1`) fit for
  the spline baseline, and with the last piece’s hazard for the
  piecewise one. It was extended by a straight line fitted to the whole
  baseline, which understated an increasing hazard there (in a Weibull
  simulation, 0.68 of the true cumulative hazard at twice the last
  endpoint, against 0.96 now). Predictions whose integration reaches
  past the data change accordingly.

- [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  with an ordinal biomarker now estimates the joint random-effects
  covariance `Sigma_fit` by maximum likelihood. Its EM used to plug in,
  for every ordinal observation, the mean of the latent score given the
  category, ignoring the score’s own variance, which underestimated the
  ordinal biomarker’s random-effects variances (in simulations by about
  40% for a random intercept and 75% for a random slope) and so the
  individual variation that
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  and
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  draw on. The EM now integrates over the ordinal biomarkers’ random
  effects by adaptive Gauss-Hermite quadrature (the continuous
  biomarkers’ random effects are integrated out exactly), accelerated by
  SQUAREM; it is deterministic and about as fast as before. Up to four
  ordinal random effects in all (e.g. two ordinal biomarkers with a
  random intercept and slope each) use quadrature; beyond that a
  stochastic-approximation EM (SAEM) is used instead, with a fixed
  internal seed so that fits are reproducible (the caller’s random
  number state is restored). With the default number of iterations SAEM
  left the random-effects variances off by about 5% in simulations of
  four ordinal random effects, which quadrature removes. Its convergence
  check no longer depends on the biomarkers’ units: the earlier one
  compared absolute changes in `Sigma_fit`, which a biomarker with
  variances in the thousands never got below, so the EM ran to its
  iteration limit. `Sigma_fit`, and the predictions from fits with an
  ordinal biomarker, change accordingly; fits with continuous biomarkers
  only are unchanged.

- [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  numbers an ordinal biomarker’s categories by the categories
  [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html)
  actually fit. `clmm()` drops a level that no observation has, but the
  joint covariance EM used the factor’s own codes, so an unused lowest
  or middle level (common after subsetting the data) misaligned every
  category above it with the thresholds and stopped the fit with
  “missing value where TRUE/FALSE needed”.

- [`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md)
  gives an error for a non-numeric (e.g. ordinal) biomarker, which its
  Gaussian imputation model cannot handle. Such a column used to be
  coerced to numeric and came back entirely `NaN`, with only a coercion
  warning.

- [`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md)
  now uses the visit time (`time_variable`) as a covariate of the
  imputation model whenever `long_sub_fixed` uses it, as documented. It
  was left out along with the subject id (both serve to align rows
  across biomarkers), so values were imputed without knowing when they
  were measured, which pulled a biomarker with a time trend towards its
  overall level (in a simulated linear trend: correlation of the imputed
  values with time -0.24 before, 0.99 now).

- [`fitIntervalBJM()`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)’s
  `long_fit_all`, the fit its predictions use, now combines the
  imputations – the Rubin’s-rules pooled fixed effects and the averaged
  residual and random-effects variances (`pooled$long_fit_all`) –
  instead of being the first imputation’s fit, so a prediction no longer
  carries one imputation’s randomness. With competing risks the
  event-type model in `survival_fit_all` likewise has its coefficients
  averaged over the imputations. A new `n_thin` argument (default 5)
  saves only every `n_thin`-th iteration after the burn-in, so the
  imputations, which come from one chain, are less correlated and the
  between-imputation variance less understated; `n_thin = 1` gives the
  previous behaviour, and the run takes
  `n_burnin + n_imputations * n_thin` iterations in all.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  computes the normalizing denominator as the numerator’s own integral
  over the prediction window plus the integral beyond it. Before, the
  denominator was a separate integral from `prediction_time` on,
  evaluated on its own grid, which discretized the window differently
  from the numerator: near the jumps of the Cox model’s step-function
  baseline hazard the two disagreed by several percent, even with fine
  grids. For pbc3 patient 2 at `prediction_time = 5`, `horizon = 3` the
  risk was 0.263 against 0.280 from a brute-force integral (now 0.281),
  and at `prediction_time = 13` the ratio exceeded 1 and was reported as
  a risk of exactly 1 (now 0.942). Risks change accordingly, typically
  by a few percent; the `bandcount2` grid now spans
  `[prediction_time + horizon, upper_bound]`.
  [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md),
  [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md),
  [`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
  and
  [`calibrationPlot()`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md)
  use the corrected risks.

- [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  now predicts the biomarker at `prediction_time + horizon` conditional
  on survival through that time, as documented (“a future biomarker
  value conditional on survival”). The event time was integrated from
  `prediction_time` on, so the prediction also averaged over event times
  before the biomarker’s own measurement time; it is now integrated from
  `prediction_time + horizon` on, in the numerator and the normalizing
  denominator alike. Predicted values change accordingly (for pbc3
  patient 2 at `prediction_time = 5`, `horizon = 1`, the serBilir mode
  moves from 1.206 to 1.193);
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  is unchanged. For an interval-censored fit the probability of an
  undetected event before `prediction_time` no longer enters, since
  survival past \`prediction_time

  - horizon`rules it out.`predictPlot()\`’s predicted biomarker curve
    uses the same computation.

- [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  now rejects a transformed response such as `log(y) ~ ...` with a clear
  error. Such a model used to fit, and then fail in
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and the other prediction functions with “undefined columns selected”;
  add the transformed variable to the data as a column instead. A
  non-numeric response treated as continuous (e.g. an ordered factor
  with `biomarker_type = "continuous"`) is also rejected up front.

- [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  matched subjects across biomarkers by `by(..., c(factor))`, which
  before R 4.1.0 grouped by the factor’s integer codes instead of its
  labels, so with ids other than `1..n` the random-effects design of one
  subject could be paired with another subject’s data. It now groups by
  the factor itself on every R version.

- [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  now takes the subjects with an observed event (the data of the
  competing-risks event-type model) from the evaluated
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) status rather
  than from a column named after its second argument. That failed for
  e.g. `Surv(time, status == 1)` (“undefined columns selected”), and
  with a 1 = censored / 2 = event coding put every subject in the
  event-type model.

- The event-type probabilities `P(D | T)` are computed with
  [`plogis()`](https://rdrr.io/r/stats/Logistic.html).
  `1 / (1 + exp(eta))` and `exp(eta)` times that gave `NaN` once
  `exp(eta)` overflowed (linear predictor above about 709).

- [`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
  and
  [`calibrationPlot()`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md)
  leave out, with a message, the at-risk subjects
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  cannot predict (e.g. no measurement of some biomarker by the
  landmark). Their `NA` risk used to make that landmark’s AUC and Brier
  score `NA` for everyone, reported as “no cases or no event-free
  subjects in the window”.

- The event-type probabilities `P(D | T)` use only the right-hand side
  of `form_conditional_cr`, so the data of the patients to predict no
  longer need an event-type column (“undefined columns selected”
  before), and a factor event type no longer warns “invalid factor
  level, NA generated” on every prediction.

- With `bandcount1`/`bandcount2`/`bandcount3 = "auto"`, the warning
  about a patient without a measurement of some biomarker is given once
  instead of once per tuning round.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  with `horizon = 0` and an interval-censored fit now also returns
  `prob_undetected_1`/`prob_undetected_2`, as it does for any other
  horizon; the risk in the empty window is still 0.

- [`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md)
  checks that torch’s LibTorch backend is installed, not just the torch
  package, and says how to install it; the torch examples and tests are
  likewise skipped without the backend.

- The error for a `long_sub_fixed` formula without the survival-time
  variable now names the biomarker and the variable, instead of “Error:
  Condition is false”.

- [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  no longer fails when
  [`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html) stops at its
  default 50 optimizer iterations (“optim problem, convergence error
  code = 1”), which happened when a random-effect variance was close to
  zero – e.g. a random slope for data with few, sparse visits per
  subject. Such a fit is now redone with `msMaxIter = 1000`, with a
  warning; if that fails too, the error suggests a simpler
  `long_sub_random`. Fits that converged before are unchanged, and other
  `lme()` errors are passed on as before.

- [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
  and
  [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
  set line widths with `linewidth` instead of `size`, so they no longer
  trigger ggplot2’s “Using `size` aesthetic for lines was deprecated”
  warning; the plots are unchanged. BJM now requires ggplot2 \>= 3.4.0,
  where `linewidth` was introduced.

- Past the last follow-up time, the baseline cumulative hazard used by
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)/[`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  now continues from its last tabulated value with the slope of the
  least-squares line through the table. It used to switch onto that line
  itself, which does not pass through the last value, so the cumulative
  hazard jumped at the last follow-up time: up in `pbc3` (risks there
  move by about 1.5%), and down whenever the hazard increases over
  follow-up (e.g. Weibull data), which gave the interval spanning the
  last follow-up time a negative probability mass.

- With competing risks, the event-type variable (the response of
  `form_conditional_cr`) may now appear in `long_sub_fixed`, as the
  backward model allows. A patient still at risk necessarily has an
  unknown (`NA`) event type, and that `NA` used to be treated as a
  missing covariate: every such patient was dropped and
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)/[`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  failed with “replacement has 1 row, data has 0”.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)/[`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  now stop with a clear error when no patient in `data_predict_all` is
  at risk at `prediction_time`, or none has a measurement of every
  biomarker.
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  used to return an empty result without comment and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  failed with “‘from’ must be a finite number”.

- The warning that the integration upper limit was capped (at 20 times
  the last follow-up time) is now only given when some patient’s
  conditional survival probability beyond the cap exceeds 1%, and
  reports how much; it used to fire whenever it exceeded 0.01%, e.g. for
  ordinary simulated Weibull data. The cap is also never below
  `prediction_time + horizon`.

- [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
  failed to draw (“Discrete values supplied to continuous scale”) for a
  patient whose survival time is unknown (`NA`), the usual case for a
  new patient: the vertical line marking the event time is now left out
  then.

- [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)/[`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
  drew risks on the biomarker’s axis scaled by twice the largest
  biomarker value, which is negative or zero when every value is `<= 0`
  (e.g. a log-scale biomarker such as `serBilir`), flipping or
  collapsing the risk axis. They now scale by twice the largest absolute
  value. Both also failed (“‘max’ not meaningful for factors”) when the
  plotted biomarker was ordinal; its history is now plotted as the
  category codes `1:K` that
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  predicts on.

- With an ordinal biomarker,
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  took each observation’s category code from the prediction data’s own
  factor levels, not the categories the model was fit with. Dropping
  unused levels
  (e.g. [`droplevels()`](https://rdrr.io/r/base/droplevels.html)),
  reordering them, or passing a character column therefore bracketed the
  latent score between the wrong thresholds, silently: in one check a
  risk of 0.53 instead of 0.10. Ordinal responses are now matched to the
  fitted categories by label, and a value that is not one of them is an
  error.

- Under competing risks, a survival time entering a biomarker’s
  `long_sub_fixed` through a transformation (e.g. `log(years)`,
  `I(years^2)`, `poly(years, 2)`) was evaluated at the first integration
  grid point for the whole integral, so
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  were wrong for such models (without competing risks they were
  correct). Plain `years` and interactions such as `years:year` were not
  affected.

- [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)’s
  candidate grid for a continuous biomarker spans the observed values
  plus five times their range on either side. With a single observation,
  or all observed values equal, the range is 0, the grid was a single
  point, and that point – the observed value – was returned as the
  prediction. The grid now uses at least the biomarker’s standard
  deviation in the training data as its span.

- [`poolLongitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/poolLongitudinalSub.md)
  failed (“no applicable method for ‘fixef’”) on fits with an ordinal
  biomarker. An ordinal biomarker’s thresholds and slopes are now pooled
  with Rubin’s rules (with an infinite complete-data df, as
  [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html)’s
  inference is asymptotic), and the pooled `long_fit_all` carries them
  where prediction reads them.

- `longitudinalSub(biomarker_type = "ordinal")` failed (“response needs
  to be a factor”) when the response was numeric, e.g. a 0/1/2 score. A
  numeric response is now treated as ordered by value.

- `imputeLongitudinal(seed = )` seeded only torch, but the MIWAE backend
  draws its completions with R’s random number generator, so results
  were not reproducible. `seed` now seeds both, and restores R’s random
  number state afterwards so the caller’s own stream is unaffected.

- [`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md)’s
  documentation now recommends `impute = "multiple"`, and explains that
  the `"single"` (mean-of-draws) completion and row-by-row imputation
  tend to understate the residual and random-effects variances,
  including the `Sigma_fit` used for prediction.

- The Breslow baseline cumulative hazard was read at the tabulated time
  *nearest* to each integration grid point instead of as the step
  function it is. An event just after `prediction_time` (e.g. at 5.002
  for `prediction_time = 5`) was then counted before the prediction
  window instead of inside it. With few events per unit of time this
  matters: in `pbc3`, patient 2’s one-year risk from year 5 rises from
  0.037 to 0.039, and the two readings converge to these different
  values as the grid is refined, so the difference is not discretization
  error.

- [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  failed with “arguments imply differing number of rows” when a variable
  used only in `long_sub_random` had a missing value. Such rows are now
  dropped, as `lme()` already did.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  returned zero risks for a negative `horizon`; it is now an error.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  now document that predictions extrapolate the baseline hazard and the
  longitudinal sub-model beyond the last follow-up time, that ordinal
  biomarkers add small Monte Carlo variation (use
  [`set.seed()`](https://rdrr.io/r/base/Random.html) for exact
  reproducibility), and that results depend slightly on which patients
  are predicted together.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md),
  and
  [`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md)
  now drop rows of `data_predict_all` measured after `prediction_time`
  (`time_variable > prediction_time`), with a warning, instead of
  silently conditioning on them. The documentation always required the
  history to stop at `prediction_time`, but nothing enforced it, and the
  README and vignette quick-start examples themselves passed patient 2’s
  full history (4 measurements after `year = 5`) to a prediction at
  `prediction_time = 5`, which uses information that would not be
  available at that time. Those examples now subset to `year <= 5`.
  [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
  and
  [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
  already truncated per landmark time and are unaffected.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  failed with “wrong sign in ‘by’ argument” when a patient’s survival
  time was only slightly after `prediction_time` (so the baseline-hazard
  extrapolation grid ended before the last training time). The grid is
  now only extended when it reaches past the last training time.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  can now predict for a patient whose event time and status are not yet
  known (`NA`), as for a genuinely new patient. Previously a missing
  status gave “non-conformable arrays” and a missing survival time gave
  “‘to’ must be a finite number”. The marginal survival model now uses
  only the right-hand side of `form_marginal_surv`, and a patient with a
  missing survival time is treated as at risk (see also the integration
  upper limit, below).

- A missing biomarker value (or covariate) in one row of
  `data_predict_all` made that patient’s whole prediction `NA`,
  silently. Each biomarker’s rows with a missing response or covariate
  are now dropped before predicting, so the prediction conditions on the
  measurements that were actually observed. A patient left with no
  observation of some biomarker still cannot be predicted, and a warning
  now names them.

- [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  failed with “no applicable method for ‘droplevels’” unless the patient
  id column was a factor (as in `pbc3`); numeric and character ids now
  work too. Relatedly,
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  looked patients up by a factor id’s internal integer codes rather than
  its labels, so with factor ids whose codes differ from their labels
  (e.g. ids `"101"`, `"205"`) it could use another patient’s covariance;
  it now matches ids by value.

- Biomarkers can now have different random-effects structures (e.g.
  `list(~ 1 | id, ~ year | id)`), or any random-effects formula, not
  just “all random intercepts” or “all random intercept + slope on
  `time_variable`”. Previously any other structure failed at prediction
  time with “non-conformable arguments”. The random-effects design is
  now built from each biomarker’s own `long_sub_random` formula.

- A competing-risks event-type model that does not include the survival
  time (e.g. `status4 ~ age + sex`) made every prediction `NA`,
  silently. It is now handled as event type not depending on event time.
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  now also rejects a survival time that enters `form_conditional_cr`
  through a transformation or interaction (e.g. `log(years)`,
  `years:age`), which prediction would otherwise have evaluated
  incorrectly; it must enter as a plain main effect.

- A stratified Cox model
  ([`strata()`](https://rdrr.io/pkg/survival/man/strata.html) in
  `form_marginal_surv`) failed at prediction time. Each patient’s
  marginal survival now uses the baseline hazard of their own stratum.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  no longer use the predicted patient’s own survival time. The
  denominator integrates over every event time after `prediction_time`;
  its grid used to stop at twice the largest recorded survival time of
  the patients being predicted – their future outcome, not available at
  `prediction_time`. The prediction therefore changed with that recorded
  time (and for a patient whose event came soon after `prediction_time`
  the integral stopped early and the risk was inflated several-fold,
  e.g. 0.70 instead of 0.10). The upper limit is now the earliest time
  by which every at-risk patient’s model-based probability of still
  being event-free has fallen below 1e-4, and the grid’s intervals are
  spaced to hold equal probability mass (so the wider range does not
  slow convergence in `bandcount2`) and start at `prediction_time`
  rather than half an interval before it. Converged predictions are
  unchanged in the cases checked; at coarse bandcounts results move by a
  few percent. Beyond the last follow-up time the baseline hazard is, as
  before, a linear extrapolation.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)’s
  numerator grid integrated over the prediction window plus one extra
  grid interval (half before `prediction_time`, half after
  `prediction_time + horizon`), inflating risks by roughly
  `1 / bandcount1` – about 10-18% at `bandcount1 = 10`. It now tiles
  exactly `(prediction_time, prediction_time + horizon]`. This was the
  main reason `bandcount1`/`bandcount2 = "auto"` reported “had not
  converged” on essentially every `pbc3` prediction; auto-tuned risks
  now converge and agree with a very fine grid to about 0.5%.

- [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)’s
  predicted value (the mode of the predictive density) snapped to the
  `bandcount3` grid, so it moved in whole grid steps as the grid changed
  – 5% off at `bandcount3 = 50` in the package’s own example – and
  `bandcount3 = "auto"` reported non-convergence even on a fine grid.
  The mode is now refined between grid points (a parabola through the
  log-density at the peak), and auto-tuning compares a predicted
  biomarker value on the scale of its predictive standard deviation
  rather than relative to the value itself (which exploded for values
  near 0). The predictive density is also no longer passed through the
  `[0, 1]` clamp meant for risk probabilities, which would have
  flattened any density peak above 1.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)’s
  `risk_prob_1`/`risk_prob_2` and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)’s
  `Y_predict` (and `Y_density`’s columns) are now named by patient id.
  Only patients still at risk at `prediction_time` are predicted, and
  they used to come back as an unnamed vector, so a patient dropped as
  not at risk silently shifted every later value.
  [`print()`](https://rdrr.io/r/base/print.html)/[`summary()`](https://rdrr.io/r/base/summary.html)
  show the ids. With `horizon <= 0`,
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  now returns a zero for every at-risk patient (and for both causes
  under competing risks) instead of a single `0` and
  `risk_prob_2 = NULL`.

- [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  estimated `Sigma_fit` with a design matrix rebuilt from the raw
  formula on the subjects retained in the joint fit, rather than with
  the basis `lme()` was fit with. For
  [`poly()`](https://rdrr.io/r/stats/poly.html),
  [`splines::ns()`](https://rdrr.io/r/splines/ns.html),
  [`splines::bs()`](https://rdrr.io/r/splines/bs.html) or
  [`factor()`](https://rdrr.io/r/base/factor.html) terms this gave a
  different basis (or factor coding) than the coefficients were
  estimated on whenever some subjects were excluded. The design now
  reuses `lme()`‘s own terms and the factor levels of the full fitting
  data. Consequently such terms in a continuous biomarker’s
  `long_sub_fixed` no longer trigger a warning (the training basis is
  reused both here and at prediction time); the warning now applies to
  `long_sub_random` and to ordinal biomarkers’ fixed effects, where the
  design is still rebuilt from the data at hand.

- The EM estimate of `Sigma_fit` had no iteration limit (all-continuous
  fits), and the mixed continuous/ordinal ECM stopped silently at 100
  iterations – before converging on the package’s own example, which
  needs about 150. They are now capped at 1000 and 500 iterations, with
  a warning if the cap is reached. A singular random-effects covariance,
  which is replaced by the identity matrix, is now reported with a
  warning instead of a bare “An error occurred” message.

- The baseline cumulative hazard past the last follow-up time is now
  evaluated directly from its linear extrapolation instead of being
  tabulated on a fixed grid of step 0.005, which assumed time was
  measured in years: with time in days, one prediction took about 7
  seconds (and the table ran to millions of rows); it now takes the same
  0.1 seconds as in years, and gives the same risk.

- [`poolLongitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/poolLongitudinalSub.md)
  now uses each coefficient’s own complete-data degrees of freedom from
  `lme()` (between-subject covariates such as age have far fewer than
  within-subject time terms) instead of the intercept’s for every
  coefficient, which overstated the df of between-subject effects;
  computes the fraction of missing information with the pooled
  Barnard-Rubin df, as in `mice::pool()`, rather than the complete-data
  df; and returns `long_fit_all`, a `longitudinalSub.BJM` object built
  from the pooled point estimates (fixed effects, residual variances,
  and averaged `Sigma_fit`) that can be passed to
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)/[`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md).

- `parallel` is no longer imported into the namespace (it is only called
  as
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)).

- Predictions no longer depend on the biomarkers’ units or break down
  with many observations. The conditional densities behind
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  and
  [`predictLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/predictLongitudinal.md)
  carry a factor `det(2 * pi * Sigma)^(-1/2)` that shrinks rapidly as
  the biomarkers’ scale or the number of observations grows. In the
  no-competing-risk case a `+ 1e-20` added to the denominator to avoid
  dividing by zero then dominated it: multiplying two biomarkers by 100
  (a change of units) took one `pbc3` patient’s risk from 0.35 to 1e-26.
  At larger scales [`det()`](https://rdrr.io/r/base/det.html) overflowed
  to `Inf`, giving a risk of 0 (or `NaN` with competing risks), and a
  patient with an outlying value could underflow every density to 0 the
  same way. The densities are now computed as log densities and
  exponentiated after a per-patient shift that cancels in every ratio,
  and the `+ 1e-20` is gone: the risk is the same in any units (0.3481
  from x1 to x1e8 in that example). `pbc3` results are unchanged.

- [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  underestimated the joint random-effects covariance `Sigma_fit`
  whenever some subject was excluded from the joint fit (a subject is
  kept only with at least one complete observation of every biomarker –
  e.g. a subject never measured for one biomarker is dropped). The EM
  update averaged the retained subjects’ `E[b b^T]` but divided by the
  number of subjects in the first biomarker’s raw data, and EM
  compounded the shortfall over iterations: with 50 of 169 `pbc3`
  subjects never measured for albumin, the diagonal of `Sigma_fit` came
  out at 7%-62% of its correct value, and predicted risks changed by up
  to a factor of 2 once corrected. Fits in which every subject is
  retained (including all of the package’s `pbc3` examples) are
  unchanged.

- [`conditionalYT()`](https://wenhaoli18.github.io/BJM/reference/conditionalYT.md)
  and
  [`conditionalYDT()`](https://wenhaoli18.github.io/BJM/reference/conditionalYDT.md)
  – the internal density functions behind
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)’s
  risk-probability output whenever 2+ longitudinal biomarkers are
  jointly fit – computed the joint Gaussian density of the stacked
  observation vector across all markers via a “trace trick”: reducing
  the quadratic form `(Y - mu)' Sigma_all_solve (Y - mu)` to
  `sum(diag(...))` of a smaller (number-of-markers-sized) matrix. That
  trace only sums the *diagonal* (same-marker) blocks of the reduced
  matrix, which silently discarded every *cross*-marker contribution of
  `Sigma_all_solve` – i.e. it implicitly treated the biomarkers as
  conditionally independent given the random effects, even though
  `Sigma_all` is deliberately built from the fitted joint random-effects
  covariance (`Sigma_fit`) specifically to capture correlation *between*
  markers. Since `Sigma_fit` is generally not block-diagonal across
  markers, this under- or over-stated
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)’s
  risk probabilities whenever the jointly-fit biomarkers had correlated
  random effects – the ordinary case for a joint model, not an edge
  case.
  [`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md)
  was not affected:
  [`conditionalYTBio()`](https://wenhaoli18.github.io/BJM/reference/conditionalYTBio.md)/
  [`conditionalYDTBio()`](https://wenhaoli18.github.io/BJM/reference/conditionalYDTBio.md)
  already computed this density directly via
  [`mvtnorm::dmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/Mvnorm.html) on
  the full covariance. Fixed by computing the quadratic form directly on
  the full stacked mean/observation vectors instead of via the trace
  reduction; verified against an independent
  [`mvtnorm::dmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/Mvnorm.html)
  reference on a real two-biomarker `pbc3` fit with correlated random
  effects (`test-conditional-density-correctness.R`). This changes the
  numeric value (but not the sign, scale of magnitude, or validity) of
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)’s
  output for any existing multi-marker fit with correlated random
  effects; the golden-master regression baselines
  (`testdata/baseline.rds`, `testdata/baseline_noCR.rds`) have been
  regenerated to reflect the corrected values.

- [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)’s
  internal [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) call
  did not pass `x = TRUE, y = TRUE`, so the fitted model did not carry
  its own design matrix and response. Downstream functions that call
  [`survival::basehaz()`](https://rdrr.io/pkg/survival/man/basehaz.html)
  or
  [`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html)
  on this fit
  (e.g. [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  at prediction time) can, in that case, need to reconstruct the model
  frame by re-evaluating the fit’s captured call – but they do so in the
  environment of the fit’s *formula*, i.e. the caller’s environment, not
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)’s
  own execution environment. Since
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  passes its `data_survival_fitting` argument to
  [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) by that same
  name, this happened to work whenever the caller’s data object was also
  literally named `data_survival_fitting` (as in every example,
  vignette, and test shipped with the package) and failed with
  `object 'data_survival_fitting' not found` for any other variable
  name. Fixed by passing `x = TRUE, y = TRUE` to the internal
  [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) call, so the
  fit is self-contained and this reconstruction is never needed.

- [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)/[`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md)
  failed with `"non-conformable arrays"` when predicting for a subject
  who had exactly one longitudinal observation to condition on, in a
  single-biomarker (univariate) model. The internal helpers
  [`build_conditional_design()`](https://wenhaoli18.github.io/BJM/reference/build_conditional_design.md)
  (`R/conditionalDesign.R`) and `process_variance()`
  (`R/processVariance.R`) both built the residual covariance piece of
  the conditional variance as `diag(Sigma_vector)`, where `Sigma_vector`
  holds one residual variance per observed row for that subject. Base
  R’s [`diag()`](https://rdrr.io/r/base/diag.html) is ambiguous on a
  length-1 numeric vector: instead of returning the intended 1x1
  diagonal matrix, it interprets the single number as a *dimension* and
  returns an NxN identity matrix, which silently corrupted the
  dimensions of the downstream covariance matrix for exactly this
  one-observation case (any subject with 2+ observations was
  unaffected). Fixed by calling
  `diag(Sigma_vector, length(Sigma_vector))` in both places, which is
  unambiguous for every length, including 1.

## BJM 0.2.0

CRAN release: 2026-09-25

### Breaking changes

- All function arguments have been renamed to a single consistent
  `snake_case` convention. The package previously mixed `dot.case`,
  `camelCase`, and `PascalCase` for the same underlying concepts (and in
  a few cases used different names for the same concept in different
  functions). Code that calls these functions using positional arguments
  is unaffected; code that uses named arguments must update the names.
  The renames are:

  | Old name                               | New name                  |
  |----------------------------------------|---------------------------|
  | `data.survival.fitting`                | `data_survival_fitting`   |
  | `data.fit.all`                         | `data_fit_all`            |
  | `data.plot.all`                        | `data_plot_all`           |
  | `data.predict.all`                     | `data_predict_all`        |
  | `data.predict.all.one` (`predictPlot`) | `data_predict_all_one`    |
  | `data.predict.all.pre` (`riskPlot`)    | `data_predict_all_pre`    |
  | `prediction.time`                      | `prediction_time`         |
  | `formMarginalSurv`                     | `form_marginal_surv`      |
  | `formConditionalCR`                    | `form_conditional_cr`     |
  | `survivalVariableAll`                  | `survival_variable_all`   |
  | `survivalTransFunction`                | `survival_trans_function` |
  | `LongSubFixed`                         | `long_sub_fixed`          |
  | `LongSubRandom`                        | `long_sub_random`         |

- Removed the `pbc2` example dataset. It was never referenced by any
  exported function, vignette, or test, and `pbc3` – the dataset
  actually used throughout the package’s examples and tests – is not a
  duplicate of it (`pbc3` recodes `sex`, log-transforms several
  biomarkers, and adds the competing-risk/transformed-time columns
  `status3`, `status4`, `status5`, and `Tyears1`-`Tyears4`). Code that
  called `data(pbc2)` should switch to `data(pbc3)` and account for
  these differences.

- Removed the exported `print_survivalSub()`, `print_longitudinalSub()`,
  `print_dynamicPrediction()`, and `print_dynamicPredictionBio()`
  functions. Each only forwarded to the corresponding S3 `print.*.BJM`
  method, so calling [`print()`](https://rdrr.io/r/base/print.html) on
  these objects (or letting them print at the console) is unaffected;
  only direct calls to the removed `print_*` functions need to switch to
  [`print()`](https://rdrr.io/r/base/print.html). `print_BJM()` has been
  renamed to `printBJM()`, since it prints a pair of independently fit
  sub-model objects together and does not participate in S3 dispatch on
  a single `BJM`-classed object.

### New features

- [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md),
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
  `dynamicPrediction()`, and
  [`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md)
  now return named lists (e.g. `risk_prob_1`/ `risk_prob_2`,
  `Y_predict`/`Y_density`/`Y_all`) with the fields documented in each
  function’s `@return` block, instead of anonymous positional lists.
  Existing code indexing results with `x[[1]]`, `x[[2]]`, etc. continues
  to work unchanged.
- [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md),
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
  `dynamicPrediction()`, and
  [`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md)
  now validate their arguments up front and fail with a specific,
  actionable message (naming the offending argument) instead of a
  cryptic error from deep inside model-fitting or indexing code.
  [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md),
  [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md),
  and
  [`cmtPlot()`](https://wenhaoli18.github.io/BJM/reference/cmtPlot.md)
  got the same treatment.
- New
  [`survivalTrans()`](https://wenhaoli18.github.io/BJM/reference/survivalTrans.md)
  helper builds the `survival_variable_all`/ `survival_trans_function`
  pair directly from a vector of cut points
  (e.g. `survivalTrans(c(1, 3, 5, 7))`), instead of requiring two
  hand-written, easy-to-misalign parallel lists.
- Every `data_*_all` argument across the pipeline (`data_fit_all`,
  `data_predict_all`, and now also `data_predict_all_one` in
  [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
  and `data_predict_all_pre` in
  [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md))
  accepts a single bare `data.frame`, reused for every biomarker,
  instead of a repeated list, when all biomarkers share the same
  measurement data.
- [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  now warns when a `long_sub_fixed` formula contains
  [`poly()`](https://rdrr.io/r/stats/poly.html) (in its default
  orthogonal mode),
  [`splines::ns()`](https://rdrr.io/r/splines/ns.html),
  [`splines::bs()`](https://rdrr.io/r/splines/bs.html), or
  [`factor()`](https://rdrr.io/r/base/factor.html). These terms
  recompute their basis/contrasts from whatever data they are given, but
  `dynamicPrediction()`/[`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md)
  rebuild the design matrix from a small, patient-specific slice of data
  at every point on the internal prediction grid, not the data the model
  was fit on – so the basis silently disagrees with the one used at
  fitting time (wrong predictions) or
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) fails
  outright when there are too few distinct values. Use
  `poly(..., raw = TRUE)`, `I(x^2)`,
  [`log()`](https://rdrr.io/r/base/Log.html),
  [`sqrt()`](https://rdrr.io/r/base/MathFun.html), or other terms that
  do not depend on the surrounding data instead.
- `bandcount1`/`bandcount2`/`bandcount3` (in `dynamicPrediction()`,
  [`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md),
  [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md),
  and
  [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md))
  no longer need to be chosen by hand: they now default to `"auto"`
  instead of a fixed number. Under `"auto"`, the value is started small
  and doubled, comparing the returned predictions to the previous round,
  until the largest relative change drops below 1%, or 2 doublings have
  been tried (so resolving a bandcount costs at most 3 prediction calls,
  not an open-ended loop).
  [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)/[`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
  resolve their `"auto"` bandcount(s) once, using a representative probe
  call, rather than repeating the search on every point in their
  internal `horizon`/landmark-time loop. If a bandcount has still not
  converged after hitting this cap, a warning reports it and the result
  at the largest value tried is returned anyway (not an error). Pass an
  explicit number, as in previous package versions, to skip auto-tuning
  and use a fixed value instead.
- New
  [`checkBandcountConvergence()`](https://wenhaoli18.github.io/BJM/reference/checkBandcountConvergence.md)
  helper gives direct, manual control over the same doubling check that
  now runs automatically by default (e.g. to use a tighter tolerance, or
  more doublings, than the built-in `"auto"` search): it runs
  `dynamicPrediction()`/
  [`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md)
  once at the bandcount value(s) you supply and once more with those
  value(s) scaled up (by default, doubled), and reports the largest
  relative change in the returned predictions – at the cost of exactly
  one extra prediction call.

### Bug fixes

- [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
  built its internal `data_predict_all` accumulator without initializing
  it first, so it could silently pick up a leftover object of the same
  name from the caller’s environment. Fixed to initialize it explicitly,
  matching
  [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md).
- The “wrap a single `data.frame` as a list” convenience documented for
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
  [`conditionalYT()`](https://wenhaoli18.github.io/BJM/reference/conditionalYT.md),
  [`conditionalYTBio()`](https://wenhaoli18.github.io/BJM/reference/conditionalYTBio.md),
  [`conditionalYDT()`](https://wenhaoli18.github.io/BJM/reference/conditionalYDT.md),
  [`conditionalYDTBio()`](https://wenhaoli18.github.io/BJM/reference/conditionalYDTBio.md),
  and `process_variance()` never actually triggered, because
  [`is.list()`](https://rdrr.io/r/base/list.html) is `TRUE` for data
  frames in R. Fixed the guard in all six places to also check
  [`is.data.frame()`](https://rdrr.io/r/base/as.data.frame.html).
- [`cmtPlot()`](https://wenhaoli18.github.io/BJM/reference/cmtPlot.md)’s
  `id_variable` argument was dead code: three internal deduplication
  steps always looked up a literal column named `"id_variable"` instead
  of the column named by the argument, so a custom `id_variable`
  silently had no effect. Fixed to look up the specified column.
- `cmtPlot(condi_time2event = NULL)` crashed with
  `object 'plot_data' not found`, because the fallback that picks the
  midpoint of `time_variable` referenced an undefined variable instead
  of the actual `data_plot_all` argument. Fixed, so
  `condi_time2event = NULL` works as documented.
- `dynamicPrediction()`,
  [`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md),
  [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md),
  and
  [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
  only checked that each element of `survival_trans_function` was a
  function, never that it actually worked. A transform that throws an
  error, or returns a character value, a vector of the wrong length, or
  a non-finite value (e.g. `log(x)` at `x <= 0`), previously only
  surfaced as a cryptic failure deep inside the per-patient prediction
  grid, or, in the non-finite case, as silently corrupted predictions
  with no error at all. Fixed by test-calling every transform once, up
  front, on the supplied `prediction_time` and validating its output,
  before any of the (potentially expensive) prediction machinery runs.

### Internal changes

- [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)’s
  documentation now includes a worked
  [`poly()`](https://rdrr.io/r/stats/poly.html)/[`splines::ns()`](https://rdrr.io/r/splines/ns.html)/[`factor()`](https://rdrr.io/r/base/factor.html)
  example, matched by an equivalent example in the package’s example
  scripts, showing that the warning described above is a prompt to
  double-check the fitted basis, not a sign that predictions from these
  terms are wrong.
- Fixed `pbc3`’s documentation, which had copied `@usage`/`@format` tags
  from `pbc2` (`data(pbc2)`, “20 variables”) instead of describing
  `pbc3` itself (`data(pbc3)`, 27 variables); the variable-by-variable
  `\describe` list was unaffected and already documented all 27 `pbc3`
  columns correctly.
- Added a `tests/testthat` suite, including golden-master
  characterization tests captured from the package’s own `pbc3` example
  data, covering both the competing-risk and no-competing-risk code
  paths.
- Extracted shared per-patient design-matrix construction out of
  [`conditionalYT()`](https://wenhaoli18.github.io/BJM/reference/conditionalYT.md)/[`conditionalYDT()`](https://wenhaoli18.github.io/BJM/reference/conditionalYDT.md)
  and
  [`conditionalYTBio()`](https://wenhaoli18.github.io/BJM/reference/conditionalYTBio.md)/[`conditionalYDTBio()`](https://wenhaoli18.github.io/BJM/reference/conditionalYDTBio.md)
  into internal helpers in `R/conditionalDesign.R`.
- Extracted shared at-risk subsetting, integration-grid setup, and
  risk-probability clamping logic out of `dynamicPrediction()` and
  [`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md)
  into internal helpers in `R/dynamicPredictionShared.R`.
- No numeric behavior change is intended by the internal changes in this
  release; all changes were verified against golden-master baselines
  captured before refactoring.

## BJM 0.1.0

CRAN release: 2026-07-04

- Initial CRAN release.
