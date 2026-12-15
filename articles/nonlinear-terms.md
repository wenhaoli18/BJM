# Nonlinear terms in longitudinal formulas

## Overview

[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) takes
each biomarker’s fixed effects (`long_sub_fixed`) and random effects
(`long_sub_random`) as ordinary
[`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html) formulas, as does
[`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
which [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
calls. So any term `lme()` accepts – polynomials, splines, factors,
interactions, log/sqrt transforms – can appear on the right-hand side.
The one thing that matters for *correctness*, not just syntax, is
whether a term’s basis depends on the data it is computed from:

- `poly(x, df, raw = TRUE)`, `I(x^2)`, `log(x)`, `sqrt(x)`, and their
  interactions compute the same value no matter what other rows are
  present. These are always safe, everywhere.
- `poly(x, df)` in its default **orthogonal** mode,
  [`splines::ns()`](https://rdrr.io/r/splines/ns.html)/
  [`splines::bs()`](https://rdrr.io/r/splines/bs.html), and
  [`factor()`](https://rdrr.io/r/base/factor.html) instead compute their
  basis/contrasts from *whatever data they are given*. BJM only caches
  and reuses the training-time basis for a **continuous** biomarker’s
  `long_sub_fixed` formula. Everywhere else – `long_sub_random`, or an
  **ordinal** biomarker’s `long_sub_fixed` – the design matrix is
  rebuilt from a single patient’s rows at prediction time, so the basis
  can silently disagree with the one the model was fit with.
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) and
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  emit a warning whenever one of these appears somewhere it isn’t
  cached.

|  | continuous `long_sub_fixed` | ordinal `long_sub_fixed` | `long_sub_random` |
|----|----|----|----|
| `poly(x, df, raw = TRUE)`, `I(x^2)`, `log(x)`, `sqrt(x)`, interactions of these | safe | safe | safe |
| `poly(x, df)` (orthogonal, the default), [`splines::ns()`](https://rdrr.io/r/splines/ns.html)/[`splines::bs()`](https://rdrr.io/r/splines/bs.html), [`factor()`](https://rdrr.io/r/base/factor.html) | safe (basis cached and reused) | warns | warns |

This vignette walks through both groups on `pbc3`, shows what the
warning looks like when a data-dependent term ends up somewhere unsafe,
and finishes with a spline term carried all the way through to
[`predict()`](https://rdrr.io/r/stats/predict.html).

``` r

library(BJM)
#> Loading required package: survival
data(pbc3)
first <- pbc3[!duplicated(pbc3$id), ]
surv <- Surv(years, status3) ~ age + sex
```

Every model below is fit to all 312 patients, the 143 censored ones
included, whose event time
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
integrates over (see
[`?fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)):
`first` has one row per patient for the survival sub-model, `surv` is
its formula, and `pbc3` has the visits. Every `long_sub_fixed` formula
also has the event time `years`, which the backward joint model needs as
a covariate. It enters linearly here, to keep the formulas short; with
the censored patients in the fit, a bounded form such as
`I(exp(-years / 5))` fits `pbc3` better and predicts better calibrated
risks (see
[`vignette("BJM-intro")`](https://wenhaoli18.github.io/BJM/articles/BJM-intro.md)).

## Terms that are always safe

### Explicit polynomials and transforms

`poly(..., raw = TRUE)` returns the raw powers `x, x^2, ..., x^df`
instead of an orthogonalized basis, so (unlike the default
[`poly()`](https://rdrr.io/r/stats/poly.html)) it computes the same
columns regardless of what other data happen to be present:

``` r

fit_poly_raw <- fitBJM(
  first, pbc3, surv,
  serBilir ~ poly(year, 2, raw = TRUE) + age + sex + years, ~ year | id, time_variable = "year"
)
```

`I(x^2)`, `log(x)`, and `sqrt(x)` are even simpler – each is just an
ordinary arithmetic transform of one column, with nothing to disagree
about:

``` r

fit_explicit <- fitBJM(
  first, pbc3, surv,
  serBilir ~ log(year + 1) + sqrt(year) + age + sex + years, ~ year | id, time_variable = "year"
)
```

### Interactions

Interactions of safe terms are themselves safe – e.g. letting the
quadratic time trend differ by age:

``` r

fit_interaction <- fitBJM(
  first, pbc3, surv,
  serBilir ~ year + I(year^2) * age + sex + years, ~ year | id, time_variable = "year"
)
```

## Terms that are safe only in a continuous biomarker’s `long_sub_fixed`

### Orthogonal `poly()`, splines, and `factor()`

Used in a continuous biomarker’s `long_sub_fixed`, these are fine: the
basis `lme()` was fit with, and the factor levels observed in the full
training data, are cached on the fitted longitudinal sub-model and
reused both when estimating `Sigma_fit` and at prediction time – never
recomputed from a smaller slice of data.
([`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
takes them from its starting fit, on the patients with an event, and
keeps them through the fit.)

``` r

fit_orthogonal_poly <- fitBJM(
  first, pbc3, surv,
  serBilir ~ year + poly(age, 2) + factor(sex) + years, ~ year | id, time_variable = "year"
)

fit_ns <- fitBJM(
  first, pbc3, surv,
  serBilir ~ splines::ns(year, df = 3) + age + sex + years, ~ year | id, time_variable = "year"
)
```

## What goes wrong elsewhere

The same [`splines::ns()`](https://rdrr.io/r/splines/ns.html) term in
`long_sub_random` – instead of `long_sub_fixed` – is not cached, because
`long_sub_random`’s design matrix is always rebuilt from whatever rows
are at hand.
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) warns
rather than silently risking a basis mismatch:

``` r

fit_ns_random <- fitBJM(
  first, pbc3, surv,
  serBilir ~ year + age + sex + years, ~ splines::ns(year, df = 2) | id, time_variable = "year"
)
#> Warning: `long_sub_random[[1]]` uses splines::ns(year, df = 2). Its
#> basis/contrasts depend on the data it is computed from, and for this formula
#> BJM rebuilds the design matrix from the data at hand (a single patient's rows
#> at prediction time) instead of reusing the training-time basis -- so this can
#> silently produce incorrect predictions, or fail outright when there are too few
#> distinct values. Prefer poly(..., raw = TRUE), I(x^2), log(), sqrt(), or other
#> terms that do not depend on the surrounding data.
```

The same warning fires for an **ordinal** biomarker’s `long_sub_fixed`,
since ordinal fits (via
[`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html)) rebuild
their design matrix from the patient-specific data at prediction time
the same way `long_sub_random` does. In both cases, switch to
`poly(..., raw = TRUE)`, `I(x^2)`,
[`log()`](https://rdrr.io/r/base/Log.html), or
[`sqrt()`](https://rdrr.io/r/base/MathFun.html).

## Precomputed event-time transforms

A transformed event-time column built once, ahead of fitting, is just an
ordinary numeric column by the time `long_sub_fixed` sees it – always
safe, including in `long_sub_random`:

``` r

pbc3_trans <- pbc3
pbc3_trans$Tyears1 <- abs(pbc3_trans$years - 1)

fit_trans <- fitBJM(
  first, pbc3_trans, surv,
  serBilir ~ year + Tyears1 + age + sex, ~ year | id, time_variable = "year",
  survival_variable_all = list("Tyears1"),
  survival_trans_function = list(function(x) abs(x - 1))
)
```

The fit, for a censored patient, and every prediction recompute the
column at each candidate event time, so name it and its function, as in
`survival_variable_all` and `survival_trans_function` above. (A censored
patient’s own value, computed from the censoring time, is not used.)
[`predict()`](https://rdrr.io/r/stats/predict.html) takes both from the
fit.

## Backward-time terms with `backwardTimeBasis()`

Such terms are functions of the event time `years` alone, so they take
the same value at every visit of a patient. Biomarkers often change with
the *backward time* instead: the time left until the event,
`u = years - year`. One example is a marker that stays flat for years
and then accelerates in the last year or two before the event. With only
`year`, `years` and `year:years`, the mean has to be linear in `u`.

[`backwardTimeBasis()`](https://wenhaoli18.github.io/BJM/reference/backwardTimeBasis.md)
adds the piecewise-linear basis `|u - c|`, one term
`I(abs(years - year - c))` per cut point `c`:

``` r

long_sub_fixed_u <- backwardTimeBasis(
  serBilir ~ year + age + sex + years,
  cut_points = c(1, 3)
)
long_sub_fixed_u
#> serBilir ~ year + age + sex + years + I(abs(years - year - 1)) + 
#>     I(abs(years - year - 3))

fit_u <- fitBJM(first, pbc3, surv, long_sub_fixed_u, ~ year | id, time_variable = "year")
```

These terms are stateless, like `I(x^2)`, so they are safe. They also
need no `survival_variable_all`/`survival_trans_function` entries. At
each candidate event time, the fit (for a censored patient) and the
predictions set `years` to that value and rebuild the fixed-effects
design from the formula, so each row’s `abs(years - year - c)` uses that
row’s own visit time; beyond the follow-up,
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) holds
the backward time at its cap (see `event_time_cap` in
[`?fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)). Use
these terms in `long_sub_fixed` only. In `long_sub_random`, the design
is built from the patient’s rows without the candidate value of `years`.

## Putting it together: a spline term through to prediction

The cached-basis guarantee above means a spline fixed effect is not just
safe to *fit* – predictions built on it are exactly as valid as with a
linear term. The spline fit from above, `fit_ns`, goes straight to
[`predict()`](https://rdrr.io/r/stats/predict.html), which evaluates the
model at every candidate event time (`years`) it integrates over:

``` r

data_predict <- pbc3[pbc3$id == 2 & pbc3$year <= 5, ]
risk <- predict(fit_ns, newdata = data_predict, prediction_time = 5, horizon = 1)
risk
#> 
#> =================================================================
#>  Dynamic Prediction - Event Risk
#> -----------------------------------------------------------------
#>   Competing risks   : No
#>   Subjects          : 1
#> -----------------------------------------------------------------
#> 
#>  Subject Risk Prob
#>        2    0.0479
#> 
#> =================================================================
```

See
[`vignette("BJM-intro", package = "BJM")`](https://wenhaoli18.github.io/BJM/articles/BJM-intro.md)
for a full analysis with
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md), and
[`?longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
for the complete list of nonlinear-term examples shown there.
