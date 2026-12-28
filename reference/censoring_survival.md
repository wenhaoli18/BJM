# Kaplan–Meier estimate of the censoring distribution

The survival function \\G(t) = P(C \> t)\\ of the censoring time, for
the inverse probability of censoring weights of
[`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md).
An event is taken to come before a censoring at the same time, so a
subject with an event at \\t\\ is no longer at risk of being censored at
\\t\\, as in the reverse Kaplan–Meier estimate of prodlim that
[`riskRegression::Score()`](https://rdrr.io/pkg/riskRegression/man/Score.html)
and pec use. `survfit(Surv(time, 1 - status) ~ 1)`, used before, kept
those subjects at risk, so where event and censoring times were tied
(times recorded in whole days or months, or visits on a schedule) the
weights, and with them the AUC and the Brier score, differed from these
tools' (by up to 0.02 in \\G\\ with times rounded to 0.1 years). Without
ties the two estimates are the same.

## Usage

``` r
censoring_survival(time, censored)
```

## Arguments

- time:

  Observed times.

- censored:

  Whether each time is a censoring (logical or 0/1).

## Value

A right-continuous step function of \\t\\.
