# Many censored subjects

The backward joint model factorizes the joint distribution as
$`f(T)\,f(Y \mid T)`$. The usual fit estimates the longitudinal
sub-model $`f(Y \mid T)`$ on the subjects with an observed event, since
only they have a known $`T`$. Prediction, however, needs $`f(Y \mid T)`$
for every $`T`$ after the prediction time. When many subjects are
censored, the events are mostly early ones, so for a patient who is
doing well the event-time effect is extrapolated well beyond the event
times it was estimated from. With a term linear in $`T`$, this pulls the
predictive distribution of $`T`$ towards early events: predicted risks
are too high, and more so at later landmarks, where the patients still
at risk are the long survivors.

[`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
warns (once per session) when the longitudinal fit has no more subjects
than the survival fit has events while at least 30% of the subjects are
censored.

## Using the censored subjects

A censored subject’s history says that $`T > C`$ and how the biomarkers
behaved until $`C`$, which is exactly the information about long event
times that the events-only fit leaves out.
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fits
the longitudinal sub-model to everyone by maximizing the observed-data
likelihood, in which a censored subject contributes
$`\int_C^\infty f(Y \mid t, X)\, dF(t \mid X) / S(C \mid X)`$ (with
competing risks, summed over the event type with $`P(D \mid T)`$).

By default (`method = "em"`) it does so exactly: the integral runs over
the survival sub-model’s own support after $`C`$ (its Breslow jump
times, merged into `n_grid` cells), and with Gaussian biomarkers the
random effects integrate out in closed form, so the EM needs no
simulation. It converges to the maximum-likelihood fit – the same on
every run, with standard errors from the observed information and the
log-likelihood in `fit$loglik` – and refits the event-type model in the
same likelihood. `method = "sem"` draws the censored event times instead
(stochastic EM and multiple imputation); it is slower, carries Monte
Carlo error, and is needed for ordinal biomarkers.

Nothing in the data says how $`f(Y \mid T)`$ changes with $`T`$ beyond
the last follow-up time $`\tau`$, so an event time there enters the
sub-models at $`\tau`$ (`event_time_cap`, by default $`\tau`$), in the
fit and in every prediction made with it. Only the probability
$`S(\tau)`$ of the survival tail then matters, and a prediction whose
window ends by $`\tau`$ does not depend on how the survival sub-model is
extrapolated.

Once the censored subjects are in the fit, the event-time effect is
estimated over long event times too, and its form matters. A term linear
in $`T`$ has the biomarkers keep changing at the same rate however far
away the event is, which they rarely do, and on `pbc3` it underestimates
the risk (below). A bounded effect such as $`\exp(-T/\kappa)`$, which
levels off far from the event, or a natural spline in `years` fits
better:

``` r

library(BJM)
data(pbc3)
pbc3_surv <- pbc3[!duplicated(pbc3$id), ]
biomarkers <- c("serBilir", "albumin", "prothrombin")
fixed <- function(b, G) {
  as.formula(sprintf(paste0("%s ~ year + age + sex + %2$s + year:%2$s + status4 + status4:year + ",
                            "status4:%2$s + status4:year:%2$s"), b, G))
}
fit_form <- function(G) {
  fx <- lapply(biomarkers, fixed, G = G)
  rd <- rep(list(~ year | id), 3)
  names(fx) <- names(rd) <- biomarkers
  fitBJM(pbc3_surv, pbc3, Surv(years, status3) ~ age + sex, fx, rd, "year",
         form_conditional_cr = status4 ~ years + age + sex)
}
forms <- c(linear = "years", exp2 = "I(exp(-years/2))", exp5 = "I(exp(-years/5))",
           exp10 = "I(exp(-years/10))")
fits <- lapply(forms, fit_form)
```

## Choosing the form of the event-time effect

`fit$loglik` is the observed-data log-likelihood of the longitudinal
(and event-type) sub-model: $`\log f(Y \mid T, D) + \log P(D \mid T)`$
for a subject with an event, $`\log \int_C^\infty \sum_d f(Y \mid t, d)
P(d \mid t)\,dF(t) - \log S(C)`$ for a censored one. Fits sharing the
survival sub-model can be compared on it, penalized by
`fit$n_parameters` (e.g. AIC); higher is better.
[`observedLongLogLik()`](https://wenhaoli18.github.io/BJM/reference/observedLongLogLik.md)
computes the longitudinal part for any fit, including the usual one on
the events.

``` r

sapply(fits, function(f) f$loglik)
sapply(fits, observedLongLogLik, data_survival = pbc3_surv, data_fit_all = pbc3,
       time_variable = "year")
```

The four fits have the same number of parameters (58). $`\exp(-T/5)`$
has the highest log-likelihood (-1724.3), $`\exp(-T/10)`$ is close
(-1725.9), the linear form is 22 units lower (-1746.0) and
$`\exp(-T/2)`$ lower still (-1768.5). A natural spline,
`splines::ns(years, knots = c(2, 5))`, gains 23 units with 24 more
parameters, which AIC does not consider worth it.

## How well it works: a simulation

The data come from a joint model in which the biomarker drives the
hazard (a shared random intercept and slope), so the backward model’s
$`f(Y \mid T)`$ is only an approximation. 500 subjects, censored
uniformly between 2 and 6 years (60% censored), biomarker every 6
months; the predicted 2-year risk at landmarks 1-3 years is compared
with each test patient’s true risk given their history (800 test
patients, 12 replicates). “Revealed $`T`$” fits the same model with
every training subject’s true event time known – the best a fit to
censored data can do.

| Mean predicted / true risk | Landmark 1 | 2 | 3 |
|----|----|----|----|
| Events only, linear in $`T`$ (the usual fit) | 1.20 | 1.27 | 1.40 |
| Events only, $`\exp(-T/5)`$ (9 replicates) | 1.03 | 1.02 | 1.07 |
| [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md), linear in $`\min(T, \tau)`$ | 1.04 | 1.06 | 1.08 |
| [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md), natural spline in $`\min(T, \tau)`$ | 1.04 | 1.04 | 1.07 |
| Revealed $`T`$, natural spline | 1.04 | 1.04 | 1.06 |

The usual fit’s overestimation grows with the landmark, and its
correlation with the true risk falls to 0.68 at landmark 3. A bounded
event-time effect corrects the mean of the events-only fit, but not its
individual risks: at landmark 3 their correlation with the true risk is
0.66 and their root mean squared error 0.17, against 0.97 and 0.07 for
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) with
the spline.
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) is
within 0.3% (spline) to 1.4% (linear) of the revealed-$`T`$ fit at every
landmark – the bias from censoring is gone. What remains is the same
with the true event times, i.e. it comes from the form of
$`f(Y \mid T)`$, not from censoring; the spline also had the calibration
slope closest to 1. The fit took about 2 seconds.

## What it changes on pbc3

Predicted over observed 3-year cumulative incidence of death (transplant
competing; Aalen-Johansen) among the patients event-free at the
landmark, out-of-fold predictions of 5-fold cross-validation, mean over
10 random splits (standard deviation over the splits at most 0.02), with
the three biomarkers above:

| Landmark (years) | 1 | 2 | 3 |
|----|----|----|----|
| Events only, linear in `years` (the usual fit) | 1.04 | 1.11 | 1.18 |
| Events only, $`\exp(-T/5)`$ | 0.97 | 1.03 | 1.00 |
| [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md), linear in `years` | 0.83 | 0.87 | 0.79 |
| [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md), $`\exp(-T/5)`$ | 0.95 | 1.00 | 0.99 |
| [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md), natural spline (knots 2, 5) | 0.93 | 1.00 | 0.98 |
| `fitBJM(method = "sem")`, $`\exp(-T/5)`$ | 0.96 | 1.01 | 0.99 |

The observed incidence (0.18, 0.20 and 0.16, among 290, 278 and 245
patients) has a standard error of 12-15% of its value, the same for
every row: the differences between rows, made on the same patients, are
much more precise than any one ratio.

- The usual fit overestimates, increasingly so at later landmarks.
- [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  with a bounded or spline event-time effect is calibrated. The exact EM
  agrees with stochastic EM, which took about five times as long (27 s
  per fit against 5 s).
- [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  with a term linear in `years` underestimates; the log-likelihood
  rejects that form (above).
- On `pbc3` the bounded form alone corrects the mean of the events-only
  fit too; the simulation shows that this does not make its individual
  risks right. The AUC is 0.906-0.913 at landmarks 1 and 2 for every
  fit, and at landmark 3 0.849-0.850 for the events-only fits against
  0.856-0.860 for
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md);
  the Brier scores agree to within 0.003.

The scripts are in `simulations/pbc3-cv` of the [source
repository](https://github.com/wenhaoli18/BJM).

## Beyond the last follow-up

A prediction reaching beyond the last follow-up rests on the survival
sub-model’s baseline hazard there, which
[`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
can only extrapolate. This matters: in earlier simulations with 3-5
years of follow-up, `fitBJM(method = "sem")` without the cap and with
the default tail *underestimated* 8-12-year risks by 0.14-0.60 (the
usual fit’s overestimation hides part of the same problem), and was
unbiased to within 0.02 with an external tail. When an external cohort
with longer follow-up is available (an earlier generation of a device, a
registry),
[`survivalSubExternal()`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md)
fits one Cox model to both with a generation indicator, so the study’s
hazard there is the external one scaled by a hazard ratio. It needs
proportional hazards between the cohorts, also where only the external
cohort is observed; the `cox.zph` test it runs on the overlap has little
power with short follow-up, so treat the borrowed tail as an assumption
to vary in a sensitivity analysis.

``` r

# sketch: study_surv / study_long are the study (one row per subject / long format),
# external_surv the external cohort (one row per subject, no biomarkers needed);
# fx, rd: the lists of formulas, as built in fit_form() above
surv_ext <- survivalSubExternal(study_surv, external_surv, Surv(years, status3) ~ age + sex)
surv_ext$external$ph_test
fit <- fitBJM(study_surv, study_long, Surv(years, status3) ~ age + sex, fx, rd, "year",
              survival_fit_all = surv_ext)
```

## The whole predictive distribution of $`T`$

`predict(type = "event_time_distribution")` returns, for each patient,
the CDF of $`T`$ at several horizons and its quantiles in one pass. The
10% quantile, for example, is a time the patient outlives with
probability 0.9 – a lower prediction bound for durability. Quantiles
beyond the last follow-up (14.3 years in `pbc3`) rest on the survival
sub-model’s tail (previous section).

``` r

history <- pbc3[pbc3$id %in% c(2, 7) & pbc3$year <= 3, ]
predict(fits$exp5, newdata = history, prediction_time = 3, horizon = c(1, 3, 5),
        type = "event_time_distribution", probs = c(0.1, 0.5, 0.9))
```
