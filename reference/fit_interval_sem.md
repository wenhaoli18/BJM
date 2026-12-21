# The stochastic EM of interval-censored fitBJM(method = "sem")

The fit described in
[`fitIntervalBJM`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md),
which [`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
calls; takes the same arguments.

## Usage

``` r
fit_interval_sem(
  data_survival,
  data_fit_all,
  form_marginal_surv,
  event_time,
  long_sub_fixed,
  long_sub_random,
  time_variable,
  survival_variable_all = NULL,
  survival_trans_function = NULL,
  form_conditional_cr = NULL,
  n_burnin = 10,
  n_imputations = 5,
  n_thin = 5,
  n_grid = 40,
  baseline = c("spline", "piecewise"),
  df = NULL,
  include_right_censored = FALSE,
  seed = NULL
)
```

## Arguments

- data_survival:

  One row per subject: the interval endpoints, the survival covariates
  and the subject id.

- data_fit_all:

  As in
  [`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md):
  one data frame per biomarker (or one shared data frame), long format,
  for every subject. The `event_time` column and the columns named in
  `survival_variable_all` are (re)filled from the imputed \\T\\.

- form_marginal_surv:

  `Surv(L, R, type = "interval2") ~ covariates`.

- event_time:

  Name of the event-time column used in `long_sub_fixed`.

- long_sub_fixed, long_sub_random:

  As in
  [`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md).

- time_variable:

  Name of the visit-time column.

- survival_variable_all, survival_trans_function:

  Transformed event-time columns, as in
  [`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
  (`NULL` if none).

- form_conditional_cr:

  Optional competing-risks (event-type) model, as in
  [`survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md),
  e.g. `type ~ Tev + x`. The event type (0/1, in `data_survival` and in
  every `data_fit_all` data frame, alongside the covariates of this
  formula) is taken as known once the event is detected; each subject's
  \\T\\ is then drawn from \\f(Y \mid T, D) P(D \mid T) f(T)\\, and this
  model, which uses \\T\\, is refit on every draw.

- n_burnin:

  Stochastic-EM iterations before draws are saved.

- n_imputations:

  Number of saved draws (and longitudinal fits).

- n_thin:

  Iterations between saved draws (1 saves every iteration after the
  burn-in). Larger values make the saved draws less correlated at the
  cost of `n_burnin + n_imputations * n_thin` iterations in all.

- n_grid:

  Grid points per subject interval.

- baseline, df:

  Baseline hazard of the survival model (see
  [`survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)).

- include_right_censored:

  See Description.

- seed:

  Optional integer seed (the global RNG state is restored).

## Value

As
[`fitIntervalBJM`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md).
