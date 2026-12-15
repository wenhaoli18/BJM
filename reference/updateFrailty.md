# Condition a frailty survival sub-model on each patient's earlier episodes

**Experimental.** With recurrent events (see
[`buildRecurrentEpisodes`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md)),
patients differ in how often they recur for reasons their covariates do
not capture: a *frailty*. A gamma frailty term in the survival
sub-model, `Surv(gap, event_any) ~ covariates + frailty(id)`, fit by
[`survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md),
models it: the hazard of patient \\i\\'s episodes is \\Z_i \lambda_0(t)
\exp(x^\top \beta)\\, with \\Z_i\\ gamma distributed with mean 1 and
variance \\\theta\\, the same for all of the patient's episodes. The
coefficients are then conditional on \\Z_i\\: they are not attenuated by
the frailty, and the effect of the episode counter does not absorb the
selection of frail patients into later episodes.

A patient's earlier episodes say how frail they are. Given them, \\Z_i\\
is gamma distributed with shape \\a_i = 1/\theta + D_i\\ and rate \\b_i
= 1/\theta + H_i\\, where \\D_i\\ is the number of earlier episodes that
ended in an event and \\H_i = \sum_j \Lambda_0(g\_{ij})
\exp(x\_{ij}^\top \beta)\\ the cumulative hazard the patient was exposed
to in them. `updateFrailty()` computes this distribution for every
patient in `episode_history` and returns the survival sub-model with it
attached (or, given a
[`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fit
with a frailty, the fit, for
[`predict()`](https://rdrr.io/r/stats/predict.html)). Passed to
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md),
[`predictRecurrentCount`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
or any other prediction function in place of `survival_fit_all`, it
replaces the distribution of the open episode's length, \\S(t \mid x) =
\exp(-\Lambda_0(t) e^{x^\top \beta})\\, by its average over the
patient's frailty, \$\$S(t \mid x, \mathrm{history}) = (1 + \Lambda_0(t)
e^{x^\top \beta} / b_i)^{-a_i},\$\$ and
[`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
carries the frailty on to the later episodes it simulates. A patient who
is not in `episode_history` – for example one at their first discharge –
is given the population distribution of the frailty (\\a_i = b_i =
1/\theta\\).

## Usage

``` r
updateFrailty(survival_fit_all, episode_history)
```

## Arguments

- survival_fit_all:

  A survival sub-model from
  [`survivalSub`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  with a gamma frailty term, e.g.
  `Surv(gap, event_any) ~ age + sex + episode + frailty(id)`; or a
  [`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fit
  with one, whose survival sub-model is then updated.

- episode_history:

  The patients' earlier episodes, one row per episode, with the columns
  `form_marginal_surv` uses (the episode length and event indicator, the
  covariates and the frailty's grouping variable), as in the
  `episode_data` of
  [`buildRecurrentEpisodes`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md).
  A history attached before is replaced.

## Value

`survival_fit_all`, with each patient's frailty distribution in
`$frailty$posterior` (columns `group`, `shape`, `rate`, `n_episodes`,
`n_events` and `mean`, the posterior mean of \\Z_i\\). For a `fitBJM`
fit, the fit, with that in its survival sub-model, ready for
[`predict()`](https://rdrr.io/r/stats/predict.html).

## Details

Patients are matched to their history by the frailty's grouping variable
(`id` in `frailty(id)`), which the prediction data must also have
([`buildRecurrentEpisodes()`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md)
keeps it). Give each prediction its own `id` and its own history:
predictions for the same patient at several discharges have different
histories.

`episode_history` should hold each patient's episodes *before* the open
one the prediction is made for, e.g.
`episodes$episode_data[episodes$episode_data$event_any == 1, ]` for the
output `episodes` of
[`buildRecurrentEpisodes()`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md)
on the patients' data up to now. The open episode itself must be left
out: prediction already conditions on it lasting at least until
`prediction_time`, and counting it again would count that time twice.
Rows whose episode did not end in an event count as censored episodes,
with a warning.

Here the information about the frailty comes from the event times alone.
If the biomarker also depends on the frailty – frailer patients have
different biomarker levels – put `frailty_score` among the biomarker's
covariates, in
[`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) or in
`longitudinalSub(..., frailty = survival_fit_all)`, so that the
biomarker shares the frailty (see
[`longitudinalSub`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)):
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
and
[`predictRecurrentCount`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
then combine the history and the open episode's biomarkers in the
frailty's distribution. A longitudinal sub-model that describes the
biomarker given the episode's length only cannot: in the simulations of
the recurrent-events article, the history and the biomarker then pulled
the prediction of the next event in opposite directions, and it came out
too moderate. Only a gamma frailty is supported (`frailty(id)`,
`survival`'s default, or `frailty.gamma(id)`).

## See also

[`buildRecurrentEpisodes`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md),
[`predictRecurrentCount`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md),
[`predictRisk`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)

## Examples

``` r
## Recurrent events whose rate varies between patients (a gamma frailty)
set.seed(1)
data_events <- do.call(rbind, lapply(1:80, function(id) {
  z <- rgamma(1, shape = 2, rate = 2)           # the patient's frailty
  time <- cumsum(rexp(10, rate = 0.5 * z))      # times of their events
  k <- sum(time < 6)                            # follow-up ends at 6
  data.frame(id = id, time = c(time[seq_len(k)], 6), status = c(rep(1, k), 0),
             age = round(50 + rnorm(1, sd = 8)))
}))
built <- buildRecurrentEpisodes(data_events)
fit <- survivalSub(built$episode_data,
                   Surv(gap, event_any) ~ age + episode + frailty(id), NULL)
fit$frailty$theta                                # estimated frailty variance
#> [1] 0.8749762

## A new patient, in their 3rd episode after two short ones
history <- data.frame(id = 1001, gap = c(0.3, 0.4), event_any = 1, age = 55,
                      episode = 1:2)
updateFrailty(fit, history)$frailty$posterior    # mean > 1: frailer than average
#>   group    shape     rate n_episodes n_events     mean
#> 1  1001 3.142888 1.447599          2        2 2.171104
```
