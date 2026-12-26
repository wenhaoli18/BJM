# Recurrent events

The backward joint model assumes each patient has *one* terminal event.
Many clinical processes do not: a heart-failure patient is discharged,
readmitted, discharged again, and so on, until death or the end of
follow-up. This page shows how to use BJM when events recur, using
hospital readmissions and death as the running example, and answers two
questions at a discharge: what the next event will be, and how many
recurrences there will be.

| Question | Function |
|----|----|
| Is the **next** event a readmission or a death, and by when? | [`predict()`](https://rdrr.io/r/stats/predict.html) on a [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fit |
| **How many** readmissions will there be in the next 6 months? | `predict(type = "recurrent_count")` on the same fit |

## The idea: restart the clock at every discharge

Cut each patient’s history into **episodes**. An episode starts at a
discharge (time 0 on its own clock) and ends at the next readmission, at
death, or when follow-up stops. Within an episode the situation is
exactly the one BJM was built for: one event, of one of two types,
preceded by biomarker measurements. So an episode is treated as a
“patient”, with these additions:

- the clock restarts at the discharge, so a readmission’s time in
  hospital is *not* time at risk;
- labs drawn during a stay, or before the first discharge, precede the
  episode they help predict and are kept with *negative* times;
- the number of the episode (1st discharge, 2nd, …) is a covariate, so a
  patient’s earlier readmissions inform the later risk.

[`buildRecurrentEpisodes()`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md)
does the cutting. Everything after it is the ordinary BJM workflow.

``` r

library(BJM)
library(ggplot2)
set.seed(2026)
```

## Example data

BJM does not ship a recurrent-event data set, so we simulate a small
cohort in the shape your own data would have. The code only makes the
example data; skip to the next section if you have your own.

``` r

# One patient: time-to-readmission and type depend on age, sex, the number of
# previous readmissions and a patient-level frailty; a biomarker's trajectory
# in each episode depends on how long that episode lasts, up to 12 months.
# Times are in months since the first (index) discharge.
simulate_patient <- function(id, follow_up = c(6, 12), max_episodes = 12) {
  age <- rnorm(1, 70, 8); sex <- rbinom(1, 1, 0.5); age_c <- (age - 70) / 10
  frailty <- rnorm(1, 0, 0.5)
  u0 <- rnorm(1, 0, 0.5) + 0.8 * frailty; u1 <- rnorm(1, 0, 0.3)
  end_of_follow_up <- if (is.null(follow_up)) Inf else runif(1, follow_up[1], follow_up[2])
  stay <- function() max(0.08, rexp(1, 1 / 0.25))        # months in hospital

  start <- 0; stay_before <- stay(); k <- 0
  events <- list(); labs <- list(); starts <- numeric(0)
  repeat {
    k <- k + 1; starts[k] <- start
    gap <- (-log(runif(1)) / (0.25 * exp(0.3 * age_c + 0.3 * sex + 0.25 * (k - 1) + frailty)))^(1 / 1.2)
    dies <- rbinom(1, 1, plogis(-2 + 0.5 * gap + 0.3 * age_c + 0.3 * (k - 1)))
    end <- start + gap
    censored <- end > end_of_follow_up
    stop_time <- if (censored) end_of_follow_up else end

    # labs: two in the stay before this discharge, one at discharge, then
    # a visit every half month while the patient is still at risk
    t <- c(start - stay_before * c(0.7, 0.3), start)
    j <- 1
    while (start + 0.5 * j < stop_time) { t <- c(t, start + 0.5 * j); j <- j + 1 }
    g <- min(gap, 12)              # a longer episode's labs look like those of one of 12 months
    mean_lab <- 5 + u0 + (-0.3 + u1) * (t - start) + 0.4 * g - 0.5 * g * (t - start) +
      0.05 * age_c + 0.2 * sex
    labs[[k]] <- data.frame(id = id, t = t, biomarker = rnorm(length(t), mean_lab, 0.4))

    row <- function(time, status, discharge = NA_real_)
      data.frame(id = id, time = time, status = status, discharge = discharge, age = age, sex = sex)
    if (censored) { events[[k]] <- row(end_of_follow_up, 0L); break }
    if (dies == 1) { events[[k]] <- row(end, 2L); break }
    next_stay <- stay()
    events[[k]] <- row(end, 1L, discharge = end + next_stay)
    if (end + next_stay >= end_of_follow_up || k >= max_episodes) break
    start <- end + next_stay; stay_before <- next_stay
  }
  list(events = do.call(rbind, events), labs = do.call(rbind, labs), starts = starts)
}

cohort <- lapply(1:300, simulate_patient)
events <- do.call(rbind, lapply(cohort, `[[`, "events"))
labs   <- do.call(rbind, lapply(cohort, `[[`, "labs"))
```

You need two tables.

**`events`: one row per readmission, death or end of follow-up.**

``` r

head(events[events$id == 1, ], 5)
#>   id     time status discharge      age sex
#> 1  1 1.575685      1  2.043283 74.16471   0
#> 2  1 4.711596      1  5.309283 74.16471   0
#> 3  1 9.484838      0        NA 74.16471   0
```

`time` is when the event happened, `status` is `1` for a readmission,
`2` for a death and `0` for the end of follow-up with nothing happening,
and `discharge` is when the stay that a readmission began ends (`NA`
when there is no stay: death, or follow-up ending). Other columns are
covariates.

**`labs`: one row per measurement, on the same time axis.**

``` r

head(labs[labs$id == 1, ], 5)
#>   id          t biomarker
#> 1  1 -0.9399152  5.574503
#> 2  1 -0.4028208  4.606169
#> 3  1  0.0000000  3.231357
#> 4  1  0.5000000  3.219372
#> 5  1  1.0000000  3.522247
```

Times before 0 are labs from the first hospital stay. The picture below
shows what one patient’s data looks like once it is cut into episodes.

![](recurrent-events_files/figure-html/timeline-1.png)

## Step 1: cut the history into episodes

``` r

built <- buildRecurrentEpisodes(events, labs, time_variable_long = "t",
                                restart_variable = "discharge", lookback = Inf)
```

- `restart_variable = "discharge"` starts each new episode at the
  discharge that ended the stay, not at the readmission. Leave it out
  when an event takes no time (a tumour recurrence, say) and the next
  episode simply starts at the event.
- `lookback = Inf` keeps labs drawn before an episode’s start – in the
  stay before it – as negative `time_in_episode`, but never reaching
  back past the previous event. The default, `0`, keeps only labs from
  the start on.

The result has two tables. `episode_data` has one row per episode:

``` r

head(built$episode_data[built$episode_data$id == 1, ], 6)
#>   id episode episode_id      gap event_any event_type      age sex
#> 1  1       1        1:1 1.575685         1          0 74.16471   0
#> 2  1       2        1:2 2.668313         1          0 74.16471   0
#> 3  1       3        1:3 4.175555         0         NA 74.16471   0
```

`gap` is the length of the episode, `event_any` says whether it ended in
an event (rather than the end of follow-up), `event_type` is `0` for a
readmission and `1` for a death, and `episode` counts the discharges.
The labs, re-clocked, are in `long_data`:

``` r

head(built$long_data[built$long_data$id == 1,
                     c("id", "episode", "t", "time_in_episode", "gap", "biomarker")], 6)
#>   id episode          t time_in_episode      gap biomarker
#> 1  1       1 -0.9399152      -0.9399152 1.575685  5.574503
#> 2  1       1 -0.4028208      -0.4028208 1.575685  4.606169
#> 3  1       1  0.0000000       0.0000000 1.575685  3.231357
#> 4  1       1  0.5000000       0.5000000 1.575685  3.219372
#> 5  1       1  1.0000000       1.0000000 1.575685  3.522247
#> 6  1       1  1.5000000       1.5000000 1.575685  2.684941
```

`time_in_episode` is the time since that episode’s discharge, negative
for labs in the stay before it. Note that `gap` is `NA` for an episode
that has not ended, which is how the prediction functions below
recognise a patient who is still at risk.

## Step 2: fit

[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fits
the usual two sub-models, on episodes instead of patients. The survival
sub-model uses `gap` as the time and `event_any` as the event, with the
episode number as a covariate, and the event-type model which kind of
event ended the episode. The biomarker model is fit on every episode:
one that was still open at the end of follow-up enters with its unknown
`gap` averaged over the survival sub-model’s distribution of it, as for
a censored patient with `pbc3`. No episode is seen to end after the last
follow-up time (here about 12 months), so nothing in the data says what
the labs of a longer one look like:
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) takes
them to look like those of an episode ending then (see “Beyond the
follow-up” in
[`?fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)), as
they do in the example data.

One choice matters: **group the biomarker model’s random effects by
episode (`episode_id`), not by patient (`id`)**. A patient’s biomarker
level is generally different at the start of each episode, because the
underlying trajectory keeps moving, so one random effect per patient is
the wrong unit; each episode is its own “subject”, as it already is in
the survival sub-model. In a simulation in which the biomarker’s current
level drives the risk, grouping by patient left BJM clearly behind a
plain logistic regression on the last lab value (AUC for a readmission
within a month 0.65 against 0.75); grouping by episode closed the gap
(0.75 against 0.75).

``` r

fit <- fitBJM(built$episode_data, built$long_data,
              form_marginal_surv = Surv(gap, event_any) ~ age + sex + episode,
              form_conditional_cr = event_type ~ gap + age + sex + episode,
              long_sub_fixed = biomarker ~ time_in_episode + age + sex + gap + gap:time_in_episode,
              long_sub_random = ~ time_in_episode | episode_id,
              time_variable = "time_in_episode")
```

## Step 3: describe the patients to predict for

A new patient is described in the same two-table form, up to *now*:
their earlier readmissions, then one last row saying “no event yet as of
now”, and their labs so far. Here are three patients who have just been
discharged, two for the first time and one for the second.

``` r

history_at_discharge <- function(p, k) {
  now <- p$starts[k]
  ev <- p$events[seq_len(k - 1), ]                       # earlier readmissions
  last <- data.frame(id = p$events$id[1], time = now + 0.001, status = 0L, discharge = NA_real_,
                     age = p$events$age[1], sex = p$events$sex[1])
  list(events = rbind(ev, last), labs = p$labs[p$labs$t <= now, ])
}

set.seed(7)
fresh <- lapply(5001:5040, simulate_patient, follow_up = NULL)
reach2 <- Filter(function(p) length(p$starts) >= 2, fresh)      # patients with a 2nd discharge
chosen <- list(
  list(p = fresh[[1]], k = 1), list(p = fresh[[2]], k = 1), list(p = reach2[[1]], k = 2))
histories <- lapply(chosen, function(x) history_at_discharge(x$p, x$k))
for (i in seq_along(histories)) {                        # give each prediction its own id
  histories[[i]]$events$id <- histories[[i]]$labs$id <- 9000 + i
}
now_events <- do.call(rbind, lapply(histories, `[[`, "events"))
now_labs   <- do.call(rbind, lapply(histories, `[[`, "labs"))

now <- buildRecurrentEpisodes(now_events, now_labs, time_variable_long = "t",
                              restart_variable = "discharge", lookback = Inf)
# each patient's last episode is the one still open
open <- now$long_data[now$long_data$episode == ave(now$long_data$episode, now$long_data$id, FUN = max), ]
head(open[, c("episode_id", "t", "time_in_episode", "gap", "biomarker", "event_type")], 4)
#>   episode_id           t time_in_episode gap biomarker event_type
#> 1     9001:1 -0.14213393     -0.14213393  NA  5.387458         NA
#> 2     9001:1 -0.06091454     -0.06091454  NA  5.468732         NA
#> 3     9001:1  0.00000000      0.00000000  NA  6.263731         NA
#> 4     9002:1 -0.05600000     -0.05600000  NA  5.488383         NA
```

The open episode’s `gap` and `event_type` are `NA`, as they must be:
what happens in it is what we are predicting. Each `episode_id` appears
once, so each prediction is its own “subject”; if you want predictions
for the same patient at several discharges, give each its own `id` (the
discharges here already differ in `episode`, but the ids you pass in
should not repeat).

## Step 4: the next event

[`predict()`](https://rdrr.io/r/stats/predict.html) is used exactly as
before. `prediction_time = 0` is the discharge; if you predict some time
after it, give the time elapsed since the discharge, and include the
labs up to then.

``` r

risk <- predict(fit, newdata = open, prediction_time = 0, horizon = 1)
round(data.frame(readmission = risk$risk_prob_1, death = risk$risk_prob_2), 3)
#>        readmission death
#> 9001:1       0.405 0.107
#> 9002:1       0.326 0.068
#> 9003:2       0.505 0.169
```

These are the probabilities that the *next* event happens within a month
and is a readmission, or a death. A longer `horizon` gives, for
instance, the probability of at least one readmission in 3 months.

## Step 5: the number of readmissions

With `type = "recurrent_count"`,
[`predict()`](https://rdrr.io/r/stats/predict.html) simulates each
patient forward, episode by episode, and counts. The first episode is
drawn given the patient’s labs (the same distribution as for the risk
above); later ones are drawn from the model given the patient’s
covariates, with the episode number advanced (and, with a frailty term,
given the patient’s frailty: see
[below](#a-frailty-in-the-survival-sub-model)). BJM has no model of how
long a stay lasts, so you supply observed stay lengths, which are
resampled.

``` r

stay_lengths <- with(events, discharge[status == 1] - time[status == 1])
count <- predict(fit, newdata = open, prediction_time = 0, horizon = 6, type = "recurrent_count",
                 stay_lengths = stay_lengths, n_sim = 400, max_stages = 30, seed = 1)
count
#> Predicted recurrences in (0, 6], 3 patient(s), 400 simulated paths each
#> mean expected count 1.577; P(>=1) 0.724; P(>=2) 0.434; P(death) 0.782
#> 
#>  episode_id mean_count p_count_0 p_count_1 p_count_2 p_count_3plus p_ge1 p_ge2
#>      9001:1       1.67     0.255     0.287     0.180         0.278 0.745 0.458
#>      9002:1       1.51     0.270     0.300     0.205         0.225 0.730 0.430
#>      9003:2       1.54     0.302     0.282     0.168         0.247 0.698 0.415
#>  p_death
#>    0.767
#>    0.677
#>    0.900
```

The simulated mortality here is far higher than in real heart failure,
so read the output as a format, not as clinical numbers. `count$summary`
has the expected number of readmissions, the probability of at least one
or two, and the probability of dying in the window; `count$counts` holds
every simulated path if you want a different summary. The figure shows
the whole distribution for each patient.

![](recurrent-events_files/figure-html/count-plot-1.png)

## Things to watch for

- **Time units.** Use one unit throughout (here months). `horizon`, the
  labs’ times and `stay_lengths` must all be in it.
- **`max_stages`.** Paths are stopped after this many episodes; the
  function warns, and sets `count$capped`, when that happens. Raise it
  for long windows or high-risk patients.
- **Covariates that change over time.** Record each one, on each row of
  `events`, as its value at the *start* of that row’s episode (age at
  the discharge, the number of earlier admissions), not at the
  readmission or death: a value measured at the event depends on how
  long the episode lasted and biases the survival sub-model. Biomarkers
  that change within an episode belong in `labs`.
- **A biomarker that differs by how the episode ends.** If the biomarker
  may behave differently before a readmission than before a death, put
  `event_type` in `long_sub_fixed` (and its interaction with
  `time_in_episode` if the trajectories differ in slope too). Without
  it, the biomarker can tell the model only when the episode will end,
  not how, and the risks of each kind of event, and the count prediction
  built from them, suffer. In the [colorectal cancer
  data](https://wenhaoli18.github.io/BJM/articles/recurrent-events-colorectal.md)
  the tumor size was clearly larger before a death, and adding
  `event_type` raised the calibration slope of the expected number of
  new lesions from 0.44 to 0.69. (In the example here the simulated
  biomarker does not depend on the kind of event, so the model leaves it
  out.)
- **Covariates that change by episode in the count prediction.** The
  episode number is advanced for you. If your survival model uses other
  episode-specific covariates that you know in advance (age at the
  discharge, say), pass `next_covariates = function(row, k)` to update
  them. Covariates built from the patient’s gap history, as in the
  section above, are best left at their observed values, which the
  default does.
- **Stay lengths that depend on the patient.** Instead of a vector to
  resample, `stay_lengths` can be a `function(row, k, n)` that draws `n`
  stay lengths for the patient whose episode `row` has just ended in a
  readmission (`k` episodes after the open one), for instance from a
  model of the stay length fit to `events`, so that older patients or
  later admissions stay longer.
- **Death, or the end of follow-up, during a stay.** Such a patient was
  not back at risk, so
  [`buildRecurrentEpisodes()`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md)
  ends their episodes at that readmission (with a message): record the
  stay’s `discharge` as the time of death or of the end of follow-up
  when they were never discharged. A death in hospital is therefore not
  an out-of-hospital death, and the count prediction’s probability of
  death (`p_death`) is that of dying after discharge.
- **The outcome columns must exist** in the prediction data. When it
  comes from
  [`buildRecurrentEpisodes()`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md)
  they do (as `NA`); if you build it by hand, add them.

## When patients differ in how often they recur

Some patients are readmitted again and again, others rarely, for reasons
the covariates do not capture: a *frailty*. A survival sub-model that
leaves it out goes wrong in two ways. Its coefficients describe the
population rather than the patient and are attenuated towards zero. And
the patients who reach a 3rd or 4th discharge are mostly the frail ones,
so the fitted effect of `episode` absorbs that selection and comes out
too large: when the count prediction rolls a patient forward, it raises
the risk of each later episode too steeply, and the expected counts come
out too extreme – too high for the patients predicted to recur most, too
low for those predicted to recur least.

### A frailty in the survival sub-model

Give the episodes of each patient a shared gamma frailty, `frailty(id)`,
in the survival sub-model:

``` r

fit_frail <- fitBJM(built$episode_data, built$long_data,
                    form_marginal_surv = Surv(gap, event_any) ~ age + sex + episode + frailty(id),
                    form_conditional_cr = event_type ~ gap + age + sex + episode,
                    long_sub_fixed = biomarker ~ time_in_episode + age + sex + gap + gap:time_in_episode,
                    long_sub_random = ~ time_in_episode | episode_id,
                    time_variable = "time_in_episode")
fit_frail$survival_fit_all$frailty$theta   # the variance of the frailty
#> [1] 0.08943597
```

The coefficients are now those of a patient with a given frailty. An
episode still open at the end of follow-up has its unknown `gap`
averaged over the gaps of *its patient*: given all of the patient’s
episodes, a patient whose other gaps were short is probably frail, and
the open episode probably ends soon.

To predict, the model also needs what each patient’s earlier episodes
were.
[`updateFrailty()`](https://wenhaoli18.github.io/BJM/reference/updateFrailty.md)
turns the earlier episodes into each patient’s frailty distribution and
attaches it to the fit, which then goes into
[`predict()`](https://rdrr.io/r/stats/predict.html) as before. Pass only
the episodes *before* the open one:

``` r

earlier <- now$episode_data[now$episode_data$event_any == 1, ]
fit_now <- updateFrailty(fit_frail, earlier)
fit_now$survival_fit_all$frailty$posterior
#>   group    shape     rate n_episodes n_events     mean
#> 1  9003 12.18118 11.77021          1        1 1.034917

count_frail <- predict(fit_now, newdata = open, prediction_time = 0, horizon = 6, type = "recurrent_count",
                       stay_lengths = stay_lengths, n_sim = 400, max_stages = 30, seed = 1)
count_frail$summary
#>   episode_id mean_count p_count_0 p_count_1 p_count_2 p_count_3plus  p_ge1
#> 1     9001:1     1.7300    0.2575    0.2400    0.2375        0.2650 0.7425
#> 2     9002:1     1.5425    0.2900    0.2875    0.1900        0.2325 0.7100
#> 3     9003:2     1.6650    0.2850    0.2625    0.1950        0.2575 0.7150
#>    p_ge2 p_death
#> 1 0.5025  0.8050
#> 2 0.4225  0.6625
#> 3 0.4525  0.9050
```

`predict(fit_now, newdata = open, prediction_time = 0, horizon = 1)`
gives the risks of the next event in the same way. The two patients at
their first discharge have no earlier episodes and are given the
population’s frailty distribution. In the count prediction each
simulated path draws the patient’s frailty – given their earlier
episodes and the length drawn for the current one – and keeps it for the
later episodes, so a path that starts with a short gap tends to continue
with short ones. Leave
[`survival::basehaz()`](https://rdrr.io/pkg/survival/man/basehaz.html)
alone with such a fit: it leaves the frailties out of the baseline
hazard, which BJM puts back in
(`fit_frail$survival_fit_all$frailty$cum_basehaz`).

### The same frailty in the biomarker

In the example data the frailty also raises the biomarker: a frail
patient’s labs are higher than another’s at any given length of episode.
The longitudinal sub-model above leaves the frailty out and describes
the labs given that length alone, so the prediction functions read a
frail patient’s high labs as a sign of a long episode, against what
their short earlier gaps say; their predicted risks of the next event
come out too moderate. Give the longitudinal sub-model the same frailty:
put `frailty_score` among its covariates.

``` r

fit_shared <- fitBJM(built$episode_data, built$long_data,
                     form_marginal_surv = Surv(gap, event_any) ~ age + sex + episode + frailty(id),
                     form_conditional_cr = event_type ~ gap + age + sex + episode,
                     long_sub_fixed = biomarker ~ time_in_episode + age + sex + gap + gap:time_in_episode +
                       frailty_score,
                     long_sub_random = ~ time_in_episode | episode_id,
                     time_variable = "time_in_episode")
fit_shared$long_fit_all$frailty_link$coefficients   # the biomarker's shift per unit of log frailty
#> biomarker 
#>  2.072868
```

The biomarker’s mean now moves with the patient’s log frailty, the
frailty of the survival sub-model. `frailty_score` is not a column of
your data.
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) adds
it: each training patient’s expected log frailty given all their
episodes. For an episode still open, that depends on when it ends, and
the EM averages over that too: a patient whose open episode ends soon is
probably frail.
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) then
corrects the random intercept’s variance for the error of the estimate
(`fit_shared$long_fit_all$frailty_link`).

The coefficient is per unit of the fitted log frailty, so it goes with
the frailty’s variance, and with 300 patients both are rough. Here they
came out at 2.1 and 0.09; the simulation shifts the biomarker by 0.8 per
unit of log frailty, and fits to 2,000 such patients put the variance at
0.14-0.31. In 11 of 12 simulated data sets of 300 patients like these,
the coefficient came out between 0.4 and 1.4, the higher the lower the
variance. In the 12th it came out at 26, with a variance near 0, and
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) left
`frailty_score` out, with a warning: the data could not determine its
coefficient. Even so, the frailty in both sub-models compared with the
other versions much as with 2,000 patients (see the simulation below).

[`predict()`](https://rdrr.io/r/stats/predict.html) takes the fit as
before, after
[`updateFrailty()`](https://wenhaoli18.github.io/BJM/reference/updateFrailty.md):

``` r

shared_now <- updateFrailty(fit_shared, earlier)
risk_shared <- predict(shared_now, newdata = open, prediction_time = 0, horizon = 1)
round(data.frame(readmission = risk_shared$risk_prob_1, death = risk_shared$risk_prob_2), 3)
#>        readmission death
#> 9001:1       0.418 0.110
#> 9002:1       0.327 0.068
#> 9003:2       0.506 0.169

count_shared <- predict(shared_now, newdata = open, prediction_time = 0, horizon = 6,
                        type = "recurrent_count", stay_lengths = stay_lengths,
                        n_sim = 400, max_stages = 30, seed = 1)
count_shared$summary
#>   episode_id mean_count p_count_0 p_count_1 p_count_2 p_count_3plus  p_ge1
#> 1     9001:1     1.7625    0.2500    0.2500    0.2175        0.2825 0.7500
#> 2     9002:1     1.6850    0.2775    0.2550    0.1925        0.2750 0.7225
#> 3     9003:2     1.4525    0.3100    0.2675    0.2325        0.1900 0.6900
#>    p_ge2 p_death
#> 1 0.5000  0.8100
#> 2 0.4675  0.6425
#> 3 0.4225  0.8850
```

The predictions now average over each patient’s frailty given both the
earlier episodes and the labs of the open one. In the count prediction,
the open episode’s length and the frailty are drawn together, so what
the labs say about the frailty also reaches the later episodes. For such
a fit [`predict()`](https://rdrr.io/r/stats/predict.html) gives these
two types, the risk and the count, and refuses `"longitudinal"` and
`"event_time_distribution"`; a frailty also needs continuous biomarkers.

### How well these work: a simulation

The simulation was like the example, but with a stronger frailty
(standard deviation 1 instead of 0.5).
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fit
each version to 2,000 patients, and predictions were made for 2,000 new
patients at their 2nd and 3rd discharges. The table gives the mean over
12 repetitions, at the 2nd / 3rd discharge. The last column put each
patient’s true frailty in both sub-models, which no real analysis can
do. It shows how well a model can do here.

|  | no frailty | `frailty(id)` | `frailty(id)` and `frailty_score` | true frailty known |
|----|----|----|----|----|
| Coefficient of age (truth 0.03 per year) | 0.017 | 0.029 | 0.029 | 0.030 |
| Coefficient of sex (truth 0.3) | 0.18 | 0.32 | 0.32 | 0.31 |
| Coefficient of `episode` (truth 0.25) | 0.34 | 0.24 | 0.24 | 0.25 |
| Readmissions in 6 months: calibration slope of the expected count | 0.82 / 0.91 | 0.92 / 1.07 | 0.94 / 0.99 | 0.98 / 0.98 |
| … AUC, 2 or more readmissions | 0.59 / 0.57 | 0.62 / 0.61 | 0.64 / 0.61 | 0.72 / 0.65 |
| … AUC, death | 0.69 / 0.68 | 0.73 / 0.77 | 0.76 / 0.78 | 0.84 / 0.87 |
| Readmission within a month: calibration slope | 0.77 / 0.80 | 1.06 / 1.31 | 0.88 / 0.94 | 0.99 / 0.99 |
| … AUC | 0.66 / 0.62 | 0.71 / 0.69 | 0.71 / 0.69 | 0.84 / 0.79 |

The slopes of the expected count are corrected for the Monte Carlo noise
of the 200 paths simulated per patient. With about 800 patients at the
3rd discharge, the slopes vary a lot from one repetition to the next
(standard error of their mean 0.03-0.06, against 0.02-0.04 at the 2nd).

- **Coefficients.** Without the frailty, the coefficients of age and sex
  were about 40% too small and the effect of `episode` a third too
  large. With it they were within 7% of the truth, although the
  simulated frailty is log-normal rather than gamma.
- **The frailty in the survival sub-model only.** The expected counts
  were better calibrated at the 2nd discharge (paired difference in the
  slope 0.10, standard error 0.01) and about as well at the 3rd. But the
  next-event risks were spread too little (slope 1.06 / 1.31), for the
  reason given above.
- **The frailty in both sub-models.** The expected counts were about as
  well calibrated as with the true frailty known (0.94 / 0.99). The
  next-event risks were much better calibrated than with `frailty(id)`
  alone, but now spread a little too much (0.88 / 0.94, against 0.99 /
  0.99 with the true frailty). That came from fitting the open episodes
  too, with this log-normal frailty: fit to the episodes that ended only
  (with `longitudinalSub(frailty = )`), the same model gave 0.96 / 1.02.
  With a gamma frailty, the one `frailty(id)` fits, both ways were about
  as well calibrated as with the true frailty (see below). The AUCs were
  at least as good as those of the other versions.

The four were also compared in other settings, 12 repetitions each, at
the 2nd / 3rd discharge:

- **The example’s milder frailty** (standard deviation 0.5). The
  calibration slope of the expected count was 0.92 / 0.87 without a
  frailty term, 0.90 / 0.89 with `frailty(id)`, 0.98 / 0.91 with the
  frailty in both sub-models and 1.00 / 0.96 with the true frailty. For
  the next event all four were close (0.88-0.98), the frailty in both
  sub-models at 0.94 / 0.91.
- **A gamma frailty** (variance 0.7), the distribution `frailty(id)`
  assumes. With the frailty in both sub-models the expected counts were
  as well calibrated as with the true frailty (0.96 / 1.02, against 0.96
  / 1.04), and the next event about as well (0.94 / 0.95, against 0.96 /
  0.97); `frailty(id)` alone again spread the next-event risks too
  little (1.07 / 1.15).
- **A biomarker that does not depend on the frailty**, with either
  frailty. The coefficient of `frailty_score` came out near 0 (-0.02 to
  0.10), and the predictions were those of `frailty(id)` alone (slopes
  within 0.02).
- **No frailty.** The frailty’s variance came out near 0 (at most
  0.0024). In half of the repetitions
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  then left `frailty_score` out, with a warning, as the data cannot
  determine its coefficient. In the others the coefficient was
  meaningless (-4.8 to 3.6) but did little harm: all versions predicted
  alike, and well (slopes 0.95-1.02).
- **Fewer patients to fit** (300, as in the example). Every version’s
  slopes were a little lower, from the noise in its estimates, but the
  versions compared as with 2,000 patients. With the stronger frailty,
  the next-event slope was 0.99 / 1.24 with `frailty(id)` and 0.83 /
  0.92 with the frailty in both sub-models, and the expected count’s
  0.85 / 0.97 and 0.89 / 0.93 (0.76 / 0.77 without a frailty term). With
  the example’s frailty, the expected count’s slope at the 2nd discharge
  was 0.92 with both sub-models, against 0.87-0.88 for the others.

No version comes close to the true frailty in discrimination: the AUC
for death was 0.76-0.78 at best, against 0.84-0.87. A few earlier gaps
and one episode’s labs say only so much about a patient’s frailty.
Whatever you fit, check the calibration of what you predict on data the
model was not fit to.

### The observed gap history as covariates

Instead of a frailty, what the patient’s own history says about how
frail they are can be put in as covariates of the survival sub-model:
whether this is the first episode, and the mean log length of the
earlier gaps. Record them on each row of `events` as their value at the
start of that row’s episode:

``` r

add_gap_history <- function(ev) {   # one patient's rows of `events`, in time order
  start <- c(0, head(ev$discharge, -1))         # each episode starts at the previous discharge
  log_gap <- log(ev$time - start)
  n <- nrow(ev)
  ev$first <- as.numeric(seq_len(n) == 1)
  ev$mean_log_gap <- c(0, cumsum(log_gap)[-n] / seq_len(n - 1))
  ev
}
events <- do.call(rbind, lapply(split(events, events$id), add_gap_history))
```

then add `first + mean_log_gap` to both survival formulas of
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
(`form_marginal_surv` and `form_conditional_cr`), and build the
prediction data the same way (the last, open row gets the mean over all
the patient’s earlier gaps). In the count prediction leave them at their
observed values for the later episodes – the default `next_covariates`
changes only `episode`. Replacing them with the gaps simulated on each
path was tried, and was no better: the observed gaps are what carries
the information about the patient.

In the simulation above, the gap history in the survival sub-model
predicted about as well as `frailty(id)` there. The calibration slopes
of the expected count were 0.91 / 1.13 against 0.92 / 1.07, and its
next-event risks too were spread too little (1.01 / 1.22 against 1.06 /
1.31). Put also among the longitudinal sub-model’s covariates
(`biomarker ~ time_in_episode + ... + first + mean_log_gap`), it brought
the next-event slope to 0.88 / 1.11, but made the expected counts more
extreme (0.84 / 1.02). The frailty in both sub-models gave 0.88 / 0.94
and 0.94 / 0.99. The gap history does not fix the coefficients either:
those of age and sex were still 45-48% too small. It stands in for the
frailty in the prediction only. At the first discharge there is no
history to use; only the frailty in both sub-models then learns anything
about the patient’s frailty, from the labs.

## What this assumes, and what it has been checked against

- Within an episode, the model is the backward joint model, and carries
  its assumptions. Across episodes, patients are linked through their
  covariates, the episode number and, with `frailty(id)`, a gamma
  frailty. **Only the first step of the count prediction uses the
  patient’s biomarkers**. With `frailty_score`, what they say about the
  frailty also reaches the later steps. Without a frailty term, a
  patient-level tendency to recur is not carried forward (see the
  section above).
- The frailty is learned from the lengths of the earlier episodes and,
  with `frailty_score`, from the labs of the open episode, but not from
  the labs of earlier episodes. It acts on the hazard of an episode
  ending, not on whether the end is a readmission or a death. With
  `frailty_score` it also shifts the biomarker’s level by the same
  amount in every episode, at every time.
- The shared frailty is fit in two steps. First the survival sub-model,
  which alone estimates the frailty’s variance. Then the longitudinal
  sub-model, given each training patient’s estimated log frailty, with
  the random intercept’s variance corrected for the error of that
  estimate.
- The stay length is resampled from the data, independently of
  everything else, unless you pass `stay_lengths` as a function (see
  “Things to watch for”).
- Without a frailty term, the survival sub-model treats a patient’s
  episodes as independent given the covariates, and the standard errors
  in `summary(fit$survival_fit_all)` ignore the correlation between a
  patient’s episodes and are too small. Add `cluster(id)` to the
  survival formula,
  `Surv(gap, event_any) ~ age + episode + cluster(id)`, for standard
  errors robust to that correlation:
  [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)’s robust
  ones, a sandwich for the event-type model, and, in
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)’s
  exact EM, one for the longitudinal sub-model’s fixed effects too, all
  clustered by patient. The estimates and the predictions do not change.
  With a frailty term, leave
  [`cluster()`](https://rdrr.io/pkg/survival/man/cluster.html) out.
- Checks so far are simulations (kept outside the package): ordinary BJM
  with one discharge per patient; several hospitalizations per patient,
  with and without a patient-level frailty; and the count prediction. In
  them, the predicted probabilities of the next event and the expected
  counts were close to the truth, and ranked patients better than
  logistic and Poisson regressions on the last lab value. A frailty that
  the survival sub-model leaves out made the next-event predictions too
  extreme (in the simulation above, calibration slopes of 0.77 / 0.80
  with the strong frailty, against 0.95 / 1.02 with none) and biased its
  coefficients; see the section above for what `frailty(id)`,
  `frailty_score` and the gap history recover. A joint frailty model
  from the `frailtypack` package, which uses event history but no
  biomarkers, ranked patients much worse; a frailty model *with*
  biomarkers (`trivPenal()`) could not be compared, as it was too slow
  and does not fit labs measured afresh at each discharge. The simulated
  disease is not calibrated to any real one.
- [Recurrent events in real
  data](https://wenhaoli18.github.io/BJM/articles/recurrent-events-colorectal.md)
  fits the model to 150 patients with metastatic colorectal cancer (new
  lesions, death and the tumor size) and cross-validates it. There, the
  tumor size improved the prediction of death about as much as a
  landmark logistic regression on it did, and no method predicted new
  lesions much better than chance. A frailty, `frailty(id)`, improved
  the prediction of the next event; `frailty_score` added nothing there.
  For the number of new lesions in a year, `type = "recurrent_count"`
  was better calibrated than a Poisson regression but ranked the
  patients with 2 or more less well.
