# Residuals and random effects of the exact-EM fit

For each biomarker, every row's fitted value and standardized (Pearson)
residual, and every subject's predicted random effects, at the EM
estimates: the posterior means of \\X(T) \beta + Z b\\, of \\(y - X(T)
\beta - Z b) / \sigma\\ and of \\b\\ given the subject's data, which for
a subject with an event are the mixed model's usual subject-level fitted
values, residuals and predicted random effects, and for a censored
subject average these over the posterior of its event time (and event
type).

## Usage

``` r
censored_em_diagnostics(blk, E, w, st_subj, n, ids, status)
```

## Arguments

- blk:

  Per-biomarker designs and estimates (from
  [`censored_em()`](https://wenhaoli18.github.io/BJM/reference/censored_em.md)).

- E:

  The E-step at the estimates.

- w:

  Each state's posterior weight.

- st_subj:

  Each state's subject.

- n:

  Number of subjects.

- ids, status:

  Each subject's id and event indicator.

## Value

A list with `residuals` and `ranef`, one data frame per biomarker: `id`,
`fitted`, `resid` and `event` (the subject had an event) by row of the
biomarker's data, and `id`, `event` and one column per random effect by
subject with data.
