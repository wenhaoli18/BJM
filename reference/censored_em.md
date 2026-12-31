# Exact EM for the longitudinal sub-model with censored subjects

Internal engine of `fitBJM(method = "em")`. Maximizes the observed-data
log-likelihood of the longitudinal sub-model (and, with competing risks,
of the event-type model), in which a subject with an event contributes
\\\log f(Y \mid T, D) + \log P(D \mid T)\\ and a censored subject \\\log
\sum_k \sum_d p_k P(d \mid t_k) f(Y \mid t_k, d)\\, where \\p_k\\ is the
survival sub-model's probability of \\T\\ in cell \\k\\ given \\T \>
C\\. The cells are the survival sub-model's own support – the Breslow
jump times in \\(C, \tau\]\\, merged into at most `n_grid` cells of
about equal mass – plus one cell for \\T \> \tau\\, in which the event
time enters the sub-models at \\\tau\\ (see `event_time_cap` in
[`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)). With
a gamma frailty in the survival sub-model, \\p_k\\ averages over the
patient's frailty given all of their episodes (see
[`censored_frailty_params()`](https://wenhaoli18.github.io/BJM/reference/censored_frailty_params.md));
with `frailty_score` among a biomarker's covariates, the censored
subject's score in cell \\k\\ is the patient's expected log frailty
given that the episode ends there (see
[`censored_cells()`](https://wenhaoli18.github.io/BJM/reference/censored_cells.md)),
and `posterior` holds it and the log frailty's variance there, whose
average over the posterior
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) takes
off the random intercept's variance.

With the biomarkers Gaussian given \\T\\, the random effects integrate
out in closed form and the E-step is exact: each state's posterior
weight, and the random effects' posterior mean and covariance given the
state. The M-step updates the fixed effects (weighted least squares),
the residual variances, the random-effects covariance (jointly across
biomarkers) and the event-type model (a weighted `glm`), so the
log-likelihood never decreases. Fitted without censoring, the fit is the
maximum-likelihood
[`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html) fit, with the
random-effects covariance estimated jointly.

## Usage

``` r
censored_em(
  data_survival,
  data_fit_all,
  id,
  time,
  status,
  long_sub_fixed,
  long_sub_random,
  survival_fit_all,
  event_time,
  event_type,
  refit_event_type,
  survival_variable_all,
  survival_trans_function,
  tau,
  n_grid,
  max_iter,
  tol,
  start_fit,
  time_variable = NULL,
  upper = NULL
)
```

## Arguments

- data_survival:

  One row per subject, with non-missing status.

- data_fit_all:

  Longitudinal data, one data frame per biomarker (the event-type column
  filled for every row).

- id:

  Name of the subject id column.

- time, status:

  Observed time and event indicator, one per row of `data_survival`.

- long_sub_fixed, long_sub_random:

  Lists of formulas, as in
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md).

- survival_fit_all:

  The survival sub-model (fit once).

- event_time, event_type:

  Names of the event-time and event-type columns (`event_type` `NULL`
  without competing risks).

- refit_event_type:

  Refit the event-type model in the EM.

- survival_variable_all, survival_trans_function:

  As in
  [`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md).

- tau:

  The event-time cap.

- n_grid:

  Largest number of cells per censored subject in \\(C, \tau\]\\.

- max_iter, tol:

  Largest number of iterations; relative change in the log-likelihood
  taken as convergence.

- start_fit:

  A
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  fit with the same formulas, used for the design (terms, contrasts) and
  as the starting value.

- time_variable:

  Name of the measurement-time column. Biomarkers whose formula has
  backward-time terms (see
  [`backward_time_variables()`](https://wenhaoli18.github.io/BJM/reference/backward_time_variables.md))
  see the backward time capped at `tau` rather than the event time, and
  a censored subject's states then run up to `tau` plus its last
  measurement time.

## Value

A list with `long_fit_all`, `survival_fit_all`, `loglik`,
`n_parameters`, `iterations`, `converged`, `trace` (the log-likelihood
at the start and after each SQUAREM step of two or three EM iterations),
`n_states` and `posterior` (each censored subject's posterior over the
states, with each state's `score` and `variance` of the log frailty;
`NA` without a frailty, or where they are the patient's own).
