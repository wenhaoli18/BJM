# Fit the survival sub-model

Fits the survival building block used by
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
and
[`dynamicPredictionBio`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md):
a marginal Cox proportional-hazards model (via
[`coxph`](https://rdrr.io/pkg/survival/man/coxph.html), with
`x = TRUE, y = TRUE` so the fit is self-contained for later prediction)
for the time-to-event outcome given `form_marginal_surv`, plus,
optionally, a logistic event-type/competing-risks model (via
[`glm`](https://rdrr.io/r/stats/glm.html) with `family = binomial`)
given `form_conditional_cr`. The competing-risks model is fit only among
subjects who experienced an event (i.e. whose censoring indicator is
non-zero), predicting which type of event occurred conditional on an
event having occurred. Together with
[`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
the object returned here forms the pair of sub-models that dynamic
prediction is built on.

## Usage

``` r
survivalSub(
  data_survival_fitting,
  form_marginal_surv,
  form_conditional_cr,
  event_time = NULL,
  baseline = c("spline", "piecewise"),
  df = NULL,
  cr_time_cap = "auto"
)
```

## Arguments

- data_survival_fitting:

  One row per subject, containing the time-to-event outcome,
  censoring/event-type indicator, and any baseline covariates referenced
  in `form_marginal_surv` or `form_conditional_cr`.

- form_marginal_surv:

  A survival formula, e.g. `Surv(time, status) ~ covariates`, passed to
  [`coxph`](https://rdrr.io/pkg/survival/man/coxph.html) to fit the
  marginal event-time model.

- form_conditional_cr:

  An optional formula for the competing-risks (event-type) model, e.g.
  `event_type ~ covariates`, passed to
  [`glm`](https://rdrr.io/r/stats/glm.html) with `family = binomial`.
  Set to `NULL` when there is only a single event type (no competing
  risks). The survival time may enter as a plain term, through a
  transformation (e.g. a spline) or in an interaction. Beyond
  `cr_time_cap` its effect is held constant (see there). The response is
  the name of the event-type column, coded 0 for the first event type
  and 1 for the second (as a number or `TRUE`/`FALSE`); with
  right-censored event times it may also be a two-level factor, whose
  first level is the first type.

- event_time:

  Only for an interval-censored outcome: the name of the event-time
  column that the longitudinal sub-model's formulas use (the exact time
  is unknown, so it is not part of `form_marginal_surv`).

- baseline:

  Only for an interval-censored outcome: the baseline hazard, `"spline"`
  (default; Royston–Parmar spline for the log cumulative hazard in log
  time) or `"piecewise"` (piecewise-constant hazard).

- df:

  Only for an interval-censored outcome: spline degrees of freedom
  (default 3) or number of pieces (default 6).

- cr_time_cap:

  The event time beyond which the event-type model holds the effect of
  the survival time constant: the event-type probabilities at any later
  time are those at `cr_time_cap`, as if the formula had
  `pmin(time, cr_time_cap)` in place of `time`. Prediction integrates
  over event times beyond the last follow-up, where the fitted time
  effect would otherwise be extrapolated on the logit scale. In a
  temporal hold-out on `pbc3` (follow-up cut at 3 years; death against
  transplantation; `status4 ~ years + age + sex`; risks from time 0 by
  the survival sub-model alone), the predicted 8-10-year cumulative
  incidence of transplantation was 1.9-2.4 times the observed with the
  linear effect extrapolated and 0.91-1.01 times with it held constant;
  that of death, 0.57-0.70 and 0.86-0.93 times (all-cause, which the
  event-type model does not affect: 0.88-0.93 times). `"auto"` (default)
  uses the largest event time the model is fit on (for an
  interval-censored outcome, the largest right end of an observed
  event's interval), so the fit itself is unchanged and only the
  extrapolation is. A number sets the time instead; the model is then
  fit with the survival time capped there. `Inf` extrapolates the fitted
  time effect, as earlier versions of BJM did.

## Value

An object of class `"survivalSub.BJM"`, a named list with elements:

- coxph_fit:

  The fitted [`coxph`](https://rdrr.io/pkg/survival/man/coxph.html)
  marginal survival model (`ic_fit`, an interval-censored PH fit, in its
  place for an interval-censored outcome).

- form_marginal_surv:

  The `form_marginal_surv` formula, as supplied.

- glm_fit:

  The fitted [`glm`](https://rdrr.io/r/stats/glm.html) competing-risks
  (event type) model, or `NULL` if `form_conditional_cr` was not
  supplied.

- form_conditional_cr:

  The `form_conditional_cr` formula, as supplied (or `NULL`).

- cr_time_cap:

  The time beyond which the event-type model's time effect is held
  constant (`Inf` when it is not, or when the model does not use the
  survival time; `NULL` without competing risks).

- cr_time_cap_auto:

  Whether `cr_time_cap` was `"auto"`, so that a refit of the event-type
  model on other data (e.g. by
  [`transportBJM`](https://wenhaoli18.github.io/BJM/reference/transportBJM.md))
  recomputes it there.

- frailty:

  Only with a frailty term: its grouping `variable`, `distribution`
  (`"gamma"`), variance `theta`, `n_groups`, the baseline cumulative
  hazard `cum_basehaz` with the fitted frailties as offsets, the
  `posterior` that
  [`updateFrailty`](https://wenhaoli18.github.io/BJM/reference/updateFrailty.md)
  attaches (`NULL` until then), and `training`, each training patient's
  frailty distribution given all of their episodes (as in `posterior`),
  which `longitudinalSub(frailty = )` uses.

## Details

**Interval censoring (experimental).** When `form_marginal_surv` is
`Surv(L, R, type = "interval2") ~ covariates` – the event is only known
to lie in `(L, R]`, with `R = NA` or `Inf` for right-censored subjects –
the marginal model is a proportional hazards model with a smooth spline
(or piecewise-constant) baseline hazard fit by maximum likelihood (see
[`icphFit()`](https://wenhaoli18.github.io/BJM/reference/icphFit.md)),
stored as `ic_fit` in place of `coxph_fit`. A
[`strata()`](https://rdrr.io/pkg/survival/man/strata.html) term gives
each stratum its own baseline hazard. With competing risks, the event
type (0/1) is taken as known once the event is detected, and
`form_conditional_cr` is fit among subjects with an observed event
(finite `R`); if it uses the event time, that column must be filled for
them, as
[`fitIntervalBJM`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
does with imputed times. Ordinary right-censored `Surv(time, status)`
outcomes are fit with `coxph` exactly as before.

**Frailty (experimental).** For recurrent episodes from
[`buildRecurrentEpisodes`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md),
a gamma frailty shared by a patient's episodes,
`Surv(gap, event_any) ~ covariates + frailty(id)`, is fit by
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)'s penalized
likelihood. Its coefficients are conditional on the frailty, and the
baseline hazard is the Breslow estimate with each patient's fitted
frailty as an offset
([`survival::basehaz()`](https://rdrr.io/pkg/survival/man/basehaz.html)
leaves it out). Prediction then averages over the frailty: over its
population distribution for a patient with no earlier episodes, and over
its distribution given the earlier episodes that
[`updateFrailty`](https://wenhaoli18.github.io/BJM/reference/updateFrailty.md)
attaches otherwise. Only a gamma frailty is supported.

**Robust standard errors.** Without a frailty, a patient's episodes are
treated as independent given the covariates, and the model-based
standard errors are too small. With `cluster(id)` in the formula, as in
`Surv(gap, event_any) ~ covariates + cluster(id)`, they are robust to
the correlation within a patient:
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)'s for the
survival model, and a sandwich estimator summing the scores by patient
for the event-type model (kept as `glm_fit$cluster_vcov`), as
[`print()`](https://rdrr.io/r/base/print.html) shows them;
[`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) (exact
EM) gives the longitudinal sub-model's the same way. The estimates and
the predictions do not change.

Events that happened before a subject's first visit (`L = 0`) only say
that the event fell between time 0 and that visit. Before the earliest
visit in the data there are no interval endpoints, so the baseline
hazard there is extrapolated, not estimated, and
[`fitIntervalBJM`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
places these subjects' event times according to that extrapolation.
[`print()`](https://rdrr.io/r/base/print.html) reports how many events
are of this kind: when they are a large share of all events (in
simulations, around a third or more), results can depend noticeably on
the assumed shape of the early hazard.

**Few events of one type.** The event-type model is a logistic
regression among the subjects with an event, so its precision is set by
the rarer event type. With fewer than 10 events of one type,
`survivalSub()` warns: no form of the model can then say how the chance
of that type changes over time, and the predicted risk of each type (not
the all-cause risk) is unreliable, more so beyond the last follow-up. In
the `pbc3` hold-out of `cr_time_cap` (8 transplants), bootstrap refits
with the time effect held constant predicted a 10-year cumulative
incidence of transplantation of 1.01 times the observed in the median,
but 95% of them lay between 0.41 and 1.66 times, against 0.62-1.30 with
the 29 transplants of the full follow-up. Leaving the time effect out
(`status4 ~ age + sex`) narrowed the range at the cost of bias (median
0.69). The information has to come from elsewhere: an external cohort
with longer follow-up
([`survivalSubExternal`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md)
fits the event-type model to both cohorts). With half of `pbc3` as the
study (cut at 3 years, about 4 transplants) and the other half as the
external cohort, the range narrowed from 0.36-2.06 to 0.56-1.22 times
the observed.

## See also

[`plot.survivalSub.BJM`](https://wenhaoli18.github.io/BJM/reference/plot.survivalSub.BJM.md):
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of the fit
draws a forest plot or the baseline cumulative hazard.

## Examples

``` r

data(pbc3)

data_survival_fitting =  pbc3[!duplicated(pbc3$id), ]

form_marginal_surv = Surv(years, status3) ~ age + sex
form_conditional_cr = NULL

survival_fit_all = survivalSub(data_survival_fitting, form_marginal_surv, 
                               form_conditional_cr)
```
