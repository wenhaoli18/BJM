# Plot a fitted longitudinal sub-model

Diagnostic plots for the per-biomarker mixed models and the shared
random-effects covariance of a
[`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
fit, one panel per biomarker:

- `"residuals"`:

  Standardized (Pearson) residuals against fitted values, with a LOESS
  smoother; a trend or a funnel shape suggests a misspecified mean or
  non-constant variance.

- `"qq"`:

  Normal Q-Q plot of the standardized residuals.

- `"ranef"`:

  Normal Q-Q plot of each predicted random effect (the model assumes
  they are normal).

- `"corr"`:

  Heat map of the correlation matrix of the multivariate random-effects
  covariance `Sigma_fit`, i.e. how the subject-level deviations of the
  different biomarkers move together.

Residual plots are drawn for continuous biomarkers only; an ordinal
biomarker (fit by
[`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html)) has no
residuals on the response scale and is left out of them with a message.

For the longitudinal sub-model of a
[`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fit by
exact EM (the default `method = "em"`), the residuals and random effects
are the EM fit's, at its estimates (the mixed models stored in the fit
keep those of the starting fit on the subjects with an event). For a
subject with an event they are the usual subject-level residuals and
predicted random effects given its event time; for a censored subject
they are averaged over the posterior of its event time given its data
(the weights in the fit's `posterior`). Censored subjects are drawn in a
second color, with their own smoother and Q-Q line, to be judged
separately: their values are averages over the event time, and their
follow-up, hence the shrinkage of their random effects, differs from
that of subjects with an event.

## Usage

``` r
# S3 method for class 'longitudinalSub.BJM'
plot(x, which = c("residuals", "qq", "ranef", "corr"), ...)
```

## Arguments

- x:

  A `longitudinalSub.BJM` object returned by
  [`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md).

- which:

  Which plot to draw: `"residuals"` (default), `"qq"`, `"ranef"` or
  `"corr"`.

- ...:

  Currently unused.

## Value

A `ggplot` object.

## Examples

``` r
# \donttest{
data(pbc3)
long_sub_fixed <- list("long1" = serBilir ~ year + age + sex + years,
                       "long2" = albumin ~ year + age + sex + years)
long_sub_random <- list("long1" = ~ year | id, "long2" = ~ year | id)
data_fit <- pbc3[pbc3$status3 == 1, ]
long_fit_all <- longitudinalSub(list(data_fit, data_fit), long_sub_fixed, long_sub_random)

plot(long_fit_all)

plot(long_fit_all, which = "qq")

plot(long_fit_all, which = "ranef")

plot(long_fit_all, which = "corr")

# }
```
