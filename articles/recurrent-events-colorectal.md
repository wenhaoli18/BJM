# Recurrent events in real data: colorectal cancer

The [recurrent
events](https://wenhaoli18.github.io/BJM/articles/recurrent-events.md)
article uses simulated hospital readmissions. This page applies the same
steps to real data, and checks the predictions by cross-validation.

## The data

The `frailtypack` package has a random subsample of 150 patients of the
FFCD 2000-05 trial, which compared sequential and combination
chemotherapy in metastatic colorectal cancer (Ducreux et al., *The
Lancet Oncology* 12, 1032-44, 2011). For each patient there are:

- `colorectal`: the times at which **new lesions** were found (the
  recurrent event), and death or the end of follow-up, in years since
  randomization;
- `colorectalLongi`: the **tumor size**, the sum of the longest
  diameters of the target lesions, measured about every two months. It
  is Box-Cox transformed (with λ = 0.3), and values below the detection
  limit are set to -3.33.

BJM does not include these data. They belong to `frailtypack` (GPL ≥ 2),
which you need to install to run this page.

``` r

library(BJM)
#> Loading required package: survival
library(survival)
data(colorectal, colorectalLongi, package = "frailtypack")

events <- data.frame(
  id = colorectal$id,
  time = colorectal$time1,
  status = ifelse(colorectal$state == 1, 2L,                  # death
                  ifelse(colorectal$new.lesions == 1, 1L, 0L)), # new lesion, or end of follow-up
  who.PS = colorectal$who.PS                                   # WHO performance status at baseline
)
labs <- colorectalLongi[, c("id", "year", "tumor.size")]
head(events[events$id == 3, ])
#>   id      time status who.PS
#> 3  3 0.5245902      1      1
#> 4  3 0.9207650      1      1
#> 5  3 0.9424658      2      1
```

Patient 3 had new lesions found at 0.52 and 0.92 years, and died at
0.94. After a new lesion the patient stays at risk, so the next episode
starts at once: there is no hospital stay and no `discharge` column.

## Step 1: episodes

To show a prediction for patients the model has not seen, three patients
are held out of the fit.

``` r

held_out <- c(20, 31, 32)
built <- buildRecurrentEpisodes(events[!events$id %in% held_out, ],
                                labs[!labs$id %in% held_out, ],
                                time_variable_long = "year")
#> buildRecurrentEpisodes(): dropped 1 row(s) of `data_long` whose year fell outside every modeled episode (before time 0 or the `lookback` window, inside a hospital stay not covered by `lookback`, or after the subject's recurrent-event process had already ended).
#> buildRecurrentEpisodes(): 134 row(s) of `data_long` fall exactly on the boundary between two episodes and are kept in both (once as the end of one, once as the start of the next).
ed <- built$episode_data
table(episode = ed$episode,
      ended_by = factor(ed$event_type, 0:1, c("new lesion", "death")), useNA = "ifany")
#>        ended_by
#> episode new lesion death <NA>
#>       1         87    41   19
#>       2         34    45    8
#>       3         11    22    1
#>       4          2     9    0
#>       5          0     2    0
```

In this sample, most first episodes end with a new lesion. Later
episodes more often end with death. Only 28 episodes were still open at
the end of follow-up. A tumor size measured on the day a new lesion is
found is kept in both episodes, as the last value of one and the first
of the next.

## Step 2: fit

With 147 patients, the model is kept small:

- the survival sub-model has the performance status and the episode
  number;
- the event type depends on these and on the gap;
- the tumor size has a random intercept and slope per episode, and its
  mean depends on the episode number, on the gap and on how the episode
  ends (`event_type`, 1 for death).

The `event_type` term matters here. Without them, the tumor size can
tell the model only *when* an episode will end, not *how*: whether in a
new lesion or in death. In these data the tumor size before a death is
clearly larger than before a new lesion, and leaving that out made the
predictions of new lesions, and of their number, much worse (see
“Further checks” below).

`cluster(id)` makes the standard errors robust to the correlation
between a patient’s episodes. It does not change the estimates.

``` r

fit <- fitBJM(built$episode_data, built$long_data,
              form_marginal_surv = Surv(gap, event_any) ~ who.PS + episode + cluster(id),
              form_conditional_cr = event_type ~ gap + who.PS + episode,
              long_sub_fixed = tumor.size ~ time_in_episode + gap + gap:time_in_episode + episode +
                event_type,
              long_sub_random = ~ time_in_episode | episode_id,
              time_variable = "time_in_episode")
fit
#> 
#> Backward joint model (fitBJM, exact EM)
#> 
#>   253 subjects with an event, 28 censored; event time held constant beyond 3.849
#>   EM converged after 33 iterations; observed-data log-likelihood -1755.44 (15 parameters)
#> 
#> Longitudinal sub-model, fixed effects (maximum likelihood; standard errors robust, clustered by id):
#> 
#>   [1] tumor.size
#>                     estimate std_error
#> (Intercept)           4.0970    0.2280
#> time_in_episode      -0.9856    0.2399
#> gap                  -0.4782    0.1373
#> episode              -0.6603    0.1452
#> event_type            0.7602    0.1994
#> time_in_episode:gap   0.1918    0.1242
#> 
#> Event-type model:
#> (Intercept)         gap     who.PS1     who.PS2     episode 
#>     -2.1470      0.3483      0.4675      0.6336      0.8977 
#> 
#> predict(x, newdata, prediction_time, horizon) makes dynamic predictions.
```

What the estimates say:

- **Episode number.** Each new lesion shortens the next episode
  (`summary(fit$survival_fit_all)` gives a hazard ratio of 1.35 per
  episode) and makes it more likely to end in death. The tumor size is
  smaller in later episodes (-0.66 per episode).
- **The gap.** An episode that will be short starts with a larger tumor
  size (`gap` -0.48 per year of gap). The tumor size falls during an
  episode, less steeply in a long one (`time_in_episode:gap` +0.19).
- **The event type.** In an episode that will end in death, the tumor
  size is 0.76 larger (on the transformed scale) than in one that will
  end in a new lesion. With the gap, this is the information about the
  coming event that BJM uses.

## Step 3: predict for the held-out patients

Here each held-out patient is seen 3 months after their first new
lesion, when their second episode is 0.25 years old. Their history is
built as in the recurrent events article: their events up to now, then a
row with status 0 at the current time.

``` r

now_of <- sapply(held_out, function(i) events$time[events$id == i][1] + 0.25)
history_events <- do.call(rbind, lapply(seq_along(held_out), function(j) {
  ev <- events[events$id == held_out[j] & events$time < now_of[j], ]
  rbind(ev, data.frame(id = held_out[j], time = now_of[j], status = 0L, who.PS = ev$who.PS[1]))
}))
history_labs <- do.call(rbind, lapply(seq_along(held_out), function(j)
  labs[labs$id == held_out[j] & labs$year <= now_of[j], ]))
now <- buildRecurrentEpisodes(history_events, history_labs, time_variable_long = "year")
#> buildRecurrentEpisodes(): 3 row(s) of `data_long` fall exactly on the boundary between two episodes and are kept in both (once as the end of one, once as the start of the next).
open <- now$long_data[now$long_data$episode == ave(now$long_data$episode, now$long_data$id, FUN = max), ]

risk <- predict(fit, newdata = open, prediction_time = 0.25, horizon = 0.5)
round(data.frame(new_lesion = risk$risk_prob_1, death = risk$risk_prob_2), 3)
#>      new_lesion death
#> 20:2      0.159 0.411
#> 31:2      0.191 0.071
#> 32:2      0.267 0.301
```

These are the risks that the next event, within 6 months, is a new
lesion or death. The number of new lesions in the next year comes from
`type = "recurrent_count"`. There are no hospital stays, so
`stay_lengths` keeps its default of 0.

``` r

count <- predict(fit, newdata = open, prediction_time = 0.25, horizon = 1,
                 type = "recurrent_count", n_sim = 400, seed = 1)
count$summary[, c("episode_id", "mean_count", "p_ge1", "p_ge2", "p_death")]
#>   episode_id mean_count  p_ge1  p_ge2 p_death
#> 1       20:2     0.2525 0.2150 0.0375  0.7425
#> 2       31:2     0.4025 0.3500 0.0475  0.2975
#> 3       32:2     0.4650 0.3675 0.0875  0.6800
```

What happened to these three patients:

- Patient 32 had a new lesion 2 months later and died within the year.
- Patient 20 died 11 months later, with no new lesion. Their tumor size
  was large and rising, and their predicted risk of death the highest.
- Patient 31 had their next new lesion after 7 months. Their tumor size
  was small, and their predicted risk of death the lowest.

Three patients cannot show whether the predictions are good. The next
section checks that.

## How well it predicts: cross-validation

The patients were split into five folds 20 times. The model was fit on
four folds and made predictions for the fifth. Predictions were made 0,
3 and 6 months into each episode that was still open, for the next 6
months. Over the three landmarks this gives 640 predictions per
repetition, with 134 deaths and 184 new lesions within the window.
Episodes censored within the window were left out (fewer than 30).

Three methods were compared:

- **BJM**: [`predict()`](https://rdrr.io/r/stats/predict.html) on the
  fit above, without
  [`cluster()`](https://rdrr.io/pkg/survival/man/cluster.html), which
  changes nothing here, and using the tumor sizes measured in the
  episode so far.
- **Survival sub-model alone**: the same fit with no tumor sizes, which
  shows what the biomarker adds.
- **Landmark logistic regression**: for each outcome, a regression on
  the last tumor size, the landmark, `who.PS` and `episode`.

The scripts are in `simulations/colorectal-cv` in the package’s source
repository.

| Mean over 20 repetitions | BJM | survival sub-model alone | landmark logistic |
|----|----|----|----|
| **Death within 6 months**: AUC | 0.72 | 0.69 | 0.71 |
| … Brier score | 0.153 | 0.156 | 0.151 |
| … calibration slope | 0.75 | 0.75 | 0.81 |
| … mean predicted risk (observed 0.209) | 0.234 | 0.231 | 0.214 |
| **New lesion within 6 months**: AUC | 0.57 | 0.57 | 0.56 |
| … Brier score | 0.204 | 0.204 | 0.206 |
| … calibration slope | 0.51 | 0.58 | 0.46 |
| … mean predicted risk (observed 0.287) | 0.266 | 0.262 | 0.286 |
| **Either event within 6 months**: AUC | 0.63 | 0.62 | 0.63 |
| … calibration slope | 0.63 | 0.69 | 0.71 |

Between repetitions the AUCs varied by about 0.01 (standard deviation).
That is only the noise of the split into folds; the sample’s own
uncertainty is larger, as the bootstrap intervals below show. The table
shows three things:

- **Death.** The tumor size adds to the survival sub-model: the AUC
  rises by about 0.03 (95% patient-bootstrap interval of the difference
  0.003 to 0.086). BJM matches the landmark logistic regression
  (interval of the difference -0.006 to 0.024).
- **New lesions.** None of the methods predicts them much better than
  chance. The size of the existing target lesions says little about when
  a new lesion appears.
- **Overfitting.** With 150 patients, every method has a calibration
  slope below 1, so its risks are too extreme. BJM also overestimates
  the risk of death a little (0.234 against 0.209).

## Further checks

The same cross-validation, with the scripts in
`simulations/colorectal-cv`, also checked:

- **A frailty helps the next-event prediction.** With `frailty(id)` in
  the survival sub-model, and each patient’s earlier episodes passed to
  [`updateFrailty()`](https://wenhaoli18.github.io/BJM/reference/updateFrailty.md),
  the AUC for the next event of either kind rose from 0.63 to 0.65. For
  a new lesion it rose from 0.57 to 0.60 (95% patient-bootstrap
  intervals of both differences above 0). Adding `frailty_score` to the
  tumor size model added nothing, and the event type showed no
  difference between patients beyond `episode`.
- **The number of new lesions in a year.**
  `predict(type = "recurrent_count")` was compared with a Poisson
  regression of the count on the last tumor size, `who.PS` and
  `episode`. BJM’s expected counts were better calibrated (slope 0.69,
  or 0.76 with the frailty, against 0.60), and ranked the patients with
  1 or more new lesions about as well (AUC 0.60-0.61 against 0.60). The
  Poisson regression ranked those with 2 or more better (0.66 against
  0.61-0.62), and BJM’s counts were too low on average (0.51 against
  0.57 observed).
- **Without `event_type`** in the tumor size model, BJM did much worse
  at both: the calibration slope of the expected count was 0.44 and the
  AUC for 2 or more new lesions 0.55, and for a new lesion as the next
  event the AUC was 0.55, with a slope of 0.33. The tumor size then
  moved the risk of when the next event comes, but not of which one it
  is.

## What this does and does not show

- This is one small sample: 150 patients, about 290 episodes and 120
  deaths. The differences between the methods are small next to their
  uncertainty, except for those noted above.
- About 4% of the tumor sizes are at the detection limit. They are
  treated here as measured values.
- The calibration slopes are for 6-month risks pooled over landmarks and
  episodes. They should not be read as the calibration of a model fit to
  a larger cohort.
