# Digital twins

A patient’s *digital twin* is a model of that patient that is updated as
their data arrive and can be run forward to show how they may fare. For
longitudinal clinical data, the twin has to forecast two things
together: how the patient’s biomarkers will evolve, and when an event
(and which event) will happen. The backward joint model does both, and
[`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
turns a fitted model into a twin: it draws complete futures for a
patient, conditional on everything measured so far. To build and
question a twin interactively, without R, try the [digital twin
demo](https://wenhaoli18.github.io/BJM/articles/twin-app.md).

| A digital twin needs | In BJM |
|----|----|
| a model of the individual patient | the joint model with the patient’s random effects |
| to be synchronized with new data | conditioning on the history up to `prediction_time` |
| to forecast the patient’s state | draws of future biomarker values and of the event time and type |
| to quantify uncertainty | many draws per patient (`n_sim`) |
| to describe patients not seen yet | a patient with no measurements is drawn from their covariates alone |

This article shows four uses on the `pbc3` data: a twin that is updated
at each visit, questions answered from the twin’s draws, virtual
patients, and twins as a prognostic covariate in a randomized trial. The
twin is a statistical, predictive model: it forecasts outcomes as
observed in the data it was fit on, and is not a mechanistic or causal
model of the disease.

``` r

library(BJM)
library(ggplot2)
data(pbc3)
```

We fit the model with
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md), as
in
[`vignette("BJM-intro")`](https://wenhaoli18.github.io/BJM/articles/BJM-intro.md):
a Cox model for death or transplantation (`status3`), a logistic model
for which of the two occurred (`status4`: 0 death, 1 transplantation),
and serum bilirubin (`serBilir`, log scale) and albumin as biomarkers,
whose course depends on the event time `years` through $`\exp(-T/5)`$.
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) uses
every patient, the censored ones included (see the [Censored
subjects](https://wenhaoli18.github.io/BJM/articles/censored-subjects.md)
article).

``` r

long_sub_fixed <- list(
  "serBilir" = serBilir ~ age + sex + year * I(exp(-years / 5)),
  "albumin"  = albumin  ~ age + sex + year * I(exp(-years / 5))
)
long_sub_random <- list("serBilir" = ~ year | id, "albumin" = ~ year | id)
fit <- fitBJM(pbc3[!duplicated(pbc3$id), ], pbc3,
              form_marginal_surv = Surv(years, status3) ~ age + sex,
              long_sub_fixed = long_sub_fixed, long_sub_random = long_sub_random,
              time_variable = "year",
              form_conditional_cr = status4 ~ years + age + sex)
```

## A twin that is updated at each visit

Patient 2 was followed for 14 years. We build their twin three times, at
years 1, 3 and 5, each time from the measurements taken so far, and draw
500 futures over the next five years. The event time and type are set to
`NA`: at each of these times they are not known yet.

``` r

patient <- pbc3[pbc3$id == 2, ]

twin_at <- function(landmark) {
  history <- patient[patient$year <= landmark, ]
  history$years <- NA
  history$status4 <- NA
  sims <- simulateTrajectory(fit, history, prediction_time = landmark,
                             times = seq(landmark, landmark + 5, by = 0.25),
                             n_sim = 500, seed = 1)
  sims$landmark <- landmark
  as.data.frame(sims)
}
twins <- do.call(rbind, lapply(c(1, 3, 5), twin_at))
```

[`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
returns one row per draw and time, so any summary is a few lines of
ordinary R. Each draw’s event time is repeated on all of its rows;
keeping the first row of each draw gives one row per future. The twin’s
risk of an event within three years grows as the patient’s bilirubin
rises:

``` r

futures <- twins[!duplicated(twins[c("landmark", "sim")]), ]
aggregate(cbind(risk_3_years = event == 1 & event_time <= landmark + 3) ~ landmark,
          data = futures, FUN = mean)
#>   landmark risk_3_years
#> 1        1        0.016
#> 2        3        0.080
#> 3        5        0.228
```

The forecast bilirubin, with every measurement the patient actually had.
Filled points are the ones the twin was built from; open points were
measured later, and show how the twin’s forecasts compare with what
happened.

``` r

bands <- aggregate(serBilir ~ landmark + year, data = twins,
                   FUN = function(v) quantile(v, c(0.05, 0.5, 0.95)))
bands <- do.call(data.frame, bands)
names(bands)[3:5] <- c("lower", "median", "upper")

measured <- merge(patient[c("year", "serBilir")], data.frame(landmark = c(1, 3, 5)))
measured$used <- ifelse(measured$year <= measured$landmark, "used by the twin", "measured later")

ggplot(bands, aes(x = year)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#2166AC", alpha = 0.2) +
  geom_line(aes(y = median), color = "#2166AC", linewidth = 1) +
  geom_point(data = measured, aes(y = serBilir, shape = used), size = 2) +
  scale_shape_manual(values = c("used by the twin" = 16, "measured later" = 1), name = NULL) +
  geom_vline(aes(xintercept = landmark), linetype = "dashed", color = "grey50") +
  facet_wrap(~ landmark, labeller = label_both) +
  ylab("serBilir") + theme_bw() + theme(legend.position = "bottom")
```

![Forecast bilirubin of patient 2 from twins built at years 1, 3 and 5,
one panel each, as a median line and 90% band over the following five
years, with the patient's actual measurements as points, filled if the
twin used them and open if they were measured later. The twin built at
year 1 forecasts a slow rise, and the later measurements lie well above
its median, in the upper part of its band; the twin built at year 3
forecasts a steeper rise, with the later measurements in the upper half
of its band; the twin built at year 5 forecasts the steepest rise, which
follows the later measurements closely. Each band widens over the five
years.](digital-twins_files/figure-html/updating-plot-1.png)

`plot(sims)` and `plot(sims, which = "event")` draw a single twin
directly; see [Plotting with
BJM](https://wenhaoli18.github.io/BJM/articles/plotting.md).

## Asking the twin questions

Because the twin is a set of draws rather than a few summary numbers, it
answers questions no single prediction function was written for. Using
the twin built at year 5:

``` r

at5 <- twins[twins$landmark == 5, ]
futures5 <- at5[!duplicated(at5$sim), ]

# median time to death or transplantation, among the futures with an event
# within follow-up
median(futures5$event_time[futures5$event == 1])
#> [1] 8.768428

# probability of being event-free at year 8 with bilirubin above 2
# (serBilir is on the log scale, so this is above about 7.4 mg/dL)
mean(sapply(split(at5, at5$sim), function(d) {
  at8 <- d[d$year == 8, ]
  !is.na(at8$serBilir) && at8$serBilir > 2
}))
#> [1] 0.138

# probability that albumin falls below 2.8 before any event, within 3 years
mean(sapply(split(at5, at5$sim), function(d) {
  window <- d[d$year <= 8 & !is.na(d$albumin), ]
  any(window$albumin < 2.8)
}))
#> [1] 0.692
```

## Covariates after the last visit

To forecast the biomarkers at a future time, the twin needs the
patient’s covariates at that time. By default it carries forward the
values in the patient’s last row. In this article’s models the
covariates are age at entry and sex, which do not change, so carrying
them forward is exact.

A covariate that does change, such as ascites or a change of treatment,
is not forecast by the model, and carrying it forward assumes it stays
as it was last seen. `future_covariates` sets a different path: each row
gives covariate values that apply from its time on, until a later row
changes them. For example, `data.frame(year = 6, ascites = "Yes")` would
set ascites from year 6 on, in a model with ascites as a covariate. With
an `id` column the rows apply to that patient only.

With this article’s models, `future_covariates` can serve as a
sensitivity check of how much the forecast depends on a covariate. Here
patient 2’s year-5 twin is drawn again with age set 10 years higher from
year 7 on. This is not a realistic scenario, since age at entry cannot
change, but it shows how the path enters the forecast.

``` r

history5 <- patient[patient$year <= 5, ]
history5$years <- NA
history5$status4 <- NA

draw_twin <- function(future_covariates = NULL) {
  simulateTrajectory(fit, history5, prediction_time = 5, times = 5:10,
                     n_sim = 500, future_covariates = future_covariates, seed = 1)
}
as_measured <- draw_twin()
older_from_7 <- draw_twin(data.frame(year = 7, age = history5$age[1] + 10))

# median forecast bilirubin at each year, among the draws still event-free
cbind(as_measured = tapply(as_measured$serBilir, as_measured$year, median, na.rm = TRUE),
      older_from_7 = tapply(older_from_7$serBilir, older_from_7$year, median, na.rm = TRUE))
#>    as_measured older_from_7
#> 5    0.9236713    0.9236713
#> 6    1.0898623    1.0898623
#> 7    1.2823257    1.1553964
#> 8    1.4334304    1.3065011
#> 9    1.5872651    1.4603359
#> 10   1.6755656    1.5486364
```

The forecasts agree up to year 6 and differ from year 7 on, by the
model’s age coefficient times 10. The history the twin conditions on is
the same in both, so the drawn event times and random effects are the
same too: `future_covariates` changes only the forecast biomarker
values. Comparing covariate paths in this way compares the outcomes the
model associates with them, not the causal effect of changing them.

## Virtual patients

A twin can also be built for a patient who has not been measured at all,
from baseline covariates alone, with the biomarkers set to `NA`. Here
two virtual patients, aged 40 and 70, otherwise alike.

``` r

virtual <- data.frame(id = c("age 40", "age 70"), year = 0, age = c(40, 70), sex = 1,
                      serBilir = NA, albumin = NA)
virtual_sims <- simulateTrajectory(fit, virtual, prediction_time = 0, times = 0:10,
                                   n_sim = 1000, seed = 1)
virtual_futures <- virtual_sims[!duplicated(virtual_sims[c("id", "sim")]), ]
aggregate(cbind(death_5_years = event == 1 & status4 == 0 & event_time <= 5,
                transplant_5_years = event == 1 & status4 == 1 & event_time <= 5,
                event_free_14_years = event == 0) ~ id,
          data = virtual_futures, FUN = mean)
#>       id death_5_years transplant_5_years event_free_14_years
#> 1 age 40         0.158              0.111               0.420
#> 2 age 70         0.420              0.002               0.208
```

The cumulative incidence of each event type, computed from the draws:

``` r

grid <- seq(0, attr(virtual_sims, "max_event_time"), length.out = 200)
incidence <- do.call(rbind, lapply(split(virtual_futures, virtual_futures$id), function(d) {
  do.call(rbind, lapply(c(death = 0, transplantation = 1), function(type) {
    data.frame(id = d$id[1], time = grid,
               event = if (type == 0) "death" else "transplantation",
               incidence = vapply(grid, function(t)
                 mean(d$event == 1 & d$status4 == type & d$event_time <= t), numeric(1)))
  }))
}))

ggplot(incidence, aes(x = time, y = incidence, color = id)) +
  geom_line(linewidth = 1) +
  facet_wrap(~ event) +
  labs(x = "year", y = "Cumulative incidence", color = NULL) +
  theme_bw()
```

![Cumulative incidence of death and of transplantation over 14 years for
two virtual patients aged 40 and 70. Death rises faster for the
70-year-old: about 0.42 by year 5 against 0.16 for the 40-year-old, and
about 0.79 by the end of follow-up at 14.3 years against 0.38.
Transplantation is more frequent for the 40-year-old, about 0.2 by the
end of follow-up, and almost absent for the
70-year-old.](digital-twins_files/figure-html/virtual-plot-1.png)

The difference between the two reflects how age is associated with the
outcomes in `pbc3`; it is not the effect of being older, and a virtual
patient is only as realistic as the covariates it is given. To build a
synthetic cohort, give each virtual patient covariates resampled from
the population of interest, as in [Plotting with
BJM](https://wenhaoli18.github.io/BJM/articles/plotting.md).

## Twins in a randomized trial

`pbc3` comes from a randomized trial of D-penicillamine against placebo
(`drug`). A common use of digital twins in trials is to predict each
participant’s outcome from their baseline data, and to adjust the
treatment comparison for that prediction, which reduces the variance of
the estimated treatment effect without biasing it, since the prediction
uses only data from before randomization (the idea behind PROCOVA).

The outcome here is bilirubin at the visit near year 2, for the 220
participants who had one. Each participant’s twin is built from their
baseline measurements alone (the event time is unknown at baseline), and
its prediction is the mean of 200 draws of their bilirubin at year 2.
With `truncate = FALSE` the draws are not cut off at the drawn event
time, so the prediction is of the biomarker itself rather than of it
among the draws still event-free.

``` r

visit_2y <- pbc3[pbc3$year > 1.5 & pbc3$year < 2.5, ]
visit_2y <- visit_2y[!duplicated(visit_2y$id), c("id", "drug", "serBilir")]
names(visit_2y)[3] <- "serBilir_2y"

baseline <- pbc3[pbc3$year == 0 & pbc3$id %in% visit_2y$id, ]
baseline$years <- NA
baseline$status3 <- NA
baseline$status4 <- NA

trial_twins <- simulateTrajectory(fit, baseline, prediction_time = 0, times = 2,
                                  n_sim = 200, truncate = FALSE, seed = 1)
prognosis <- aggregate(cbind(twin_serBilir = serBilir) ~ id, data = trial_twins, FUN = mean)
trial <- merge(visit_2y, prognosis, by = "id")

cor(trial$twin_serBilir, trial$serBilir_2y)
#> [1] 0.8040593
```

The treatment effect on bilirubin at year 2, without and with the twin’s
prediction as a covariate:

``` r

unadjusted <- lm(serBilir_2y ~ drug, data = trial)
adjusted <- lm(serBilir_2y ~ drug + twin_serBilir, data = trial)
rbind(unadjusted = coef(summary(unadjusted))["drugD-penicil", ],
      twin_adjusted = coef(summary(adjusted))["drugD-penicil", ])
#>                  Estimate Std. Error    t value  Pr(>|t|)
#> unadjusted    -0.03056175 0.15509068 -0.1970573 0.8439663
#> twin_adjusted -0.08384410 0.09229276 -0.9084580 0.3646441

# sample size the unadjusted analysis would need for the same precision,
# relative to the trial's
(coef(summary(unadjusted))["drugD-penicil", "Std. Error"] /
   coef(summary(adjusted))["drugD-penicil", "Std. Error"])^2
#> [1] 2.823814
```

Both analyses agree that D-penicillamine has no clear effect on
bilirubin, as the trial found; the adjusted one estimates it with a much
smaller standard error, which in a new trial would translate into fewer
patients for the same power. Two caveats apply to this illustration:

- The twins here were fit on the same `pbc3` data, including the trial’s
  outcomes. In practice the model is fit on historical data, such as
  earlier trials or registries, and frozen before the trial starts.
- Most of the gain here comes from baseline bilirubin, which the twin
  carries forward; adjusting for it directly gives a similar standard
  error. A twin earns its keep when it combines many baseline biomarkers
  and covariates, measured irregularly, into one prediction.

## What the twin assumes

The twin inherits the assumptions of the fitted model, and adds a few of
its own (see
[`?simulateTrajectory`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
for details):

- **Fixed parameters.** The draws use the estimated parameters as if
  they were known, so the spread of the futures reflects differences
  between patients and measurement error, not uncertainty in the
  estimates.
- **Follow-up limits.** Event times after the last follow-up time of the
  data (`max_event_time`) are reported as event-free through it, rather
  than extrapolated.
- **Carried-forward covariates.** Future biomarker values use each
  covariate’s last value, unless `future_covariates` gives another path.
- **Who the longitudinal model describes.**
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  fits the biomarker models to every patient, the censored ones
  included, so they describe the trajectories of patients whose event
  comes late as well as early. The data say nothing about event times
  beyond the end of follow-up: the models treat such an event time as
  the end of follow-up (`event_time_cap`), so a twin of a patient who
  will be event-free for a long time has the biomarkers of one whose
  event comes at the end of follow-up.
