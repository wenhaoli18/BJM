# Plot simulated futures

Plots the draws of
[`simulateTrajectory`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md),
pooling every draw of the patients chosen by `id` (all of them by
default: one patient's draws picture that patient's predictive
distribution, one draw each of a synthetic cohort pictures the cohort):

- `"trajectory"`:

  One panel per biomarker. For a continuous biomarker, `n_paths` of the
  simulated trajectories as thin lines, with the median and the central
  `level` interval of the draws at each time, and the measurements
  conditioned on as points. For an ordinal biomarker, the share of the
  draws in each category at each time. With `truncate = TRUE` in
  [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  the summaries at a time describe the draws still event-free then.

- `"event"`:

  The cumulative incidence of the event (of each event type, with
  competing risks) after `prediction_time`, computed from the drawn
  event times.

## Usage

``` r
# S3 method for class 'simulateTrajectory.BJM'
plot(
  x,
  which = c("trajectory", "event"),
  id = NULL,
  n_paths = 30,
  level = 0.9,
  ...
)
```

## Arguments

- x:

  A `simulateTrajectory.BJM` object returned by
  [`simulateTrajectory`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md).

- which:

  `"trajectory"` (default) or `"event"`.

- id:

  Patient id(s) whose draws to plot; `NULL` (default) for all.

- n_paths:

  Number of simulated trajectories drawn as lines (the first ones; the
  draws are independent, so they are a random sample).

- level:

  Coverage of the interval drawn around the median.

- ...:

  Currently unused.

## Value

A `ggplot` object.

## Examples

``` r
# \donttest{
data(pbc3)
fit <- fitBJM(pbc3[!duplicated(pbc3$id), ], pbc3, Surv(years, status3) ~ age + sex,
              long_sub_fixed = list(serBilir ~ year + age + sex + I(exp(-years / 5)),
                                    albumin ~ year + age + sex + I(exp(-years / 5))),
              long_sub_random = list(~ year | id, ~ year | id), time_variable = "year")
history <- pbc3[pbc3$id == 2 & pbc3$year <= 3, ]
sims <- simulateTrajectory(fit, history, prediction_time = 3, times = seq(3, 8, by = 0.5),
                           n_sim = 200, seed = 1)
plot(sims)

plot(sims, which = "event")

# }
```
