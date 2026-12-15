# Simulation study for the frailty in the recurrent-event extension (experimental)

Kept outside the package build (see `.Rbuildignore`). Checks two problems of
the recurrent-event extension of BJM 0.3.2 when patients have a frailty that
the covariates do not capture, and the fixes. The first fix is a gamma
frailty in the survival sub-model (`Surv(gap, event_any) ~ ... + frailty(id)`),
with `updateFrailty()` and the frailty-aware `predictRisk()` /
`predictRecurrentCount()`. The second shares that frailty with the
longitudinal sub-model (`longitudinalSub(..., + frailty_score, frailty = )`).
`fitBJM()` fits both to every episode, the ones still open at the end of
follow-up included (`... + frailty(id)` in `form_marginal_surv`,
`+ frailty_score` in `long_sub_fixed`), as the recurrent-events article
does; the `_em` arms of `eval4.R` and `em_bias.R` check it.

1. The Cox coefficients of a survival sub-model without the frailty are
   attenuated, and the effect of the episode number is inflated by the
   selection of frail patients into later episodes.
2. `predictRecurrentCount()`'s expected counts are too extreme (calibration
   slope well below 1), most at later discharges.
3. Found along the way: with the frailty in the survival sub-model only, the
   next-event predictions are too moderate when the biomarker also depends on
   the frailty. The frailty shared with the longitudinal sub-model fixes this;
   see the first results section (`eval4.R`).

## Data-generating process

`dgp.R` is the simulation of `vignettes/articles/recurrent-events.Rmd`, with
the standard deviation of the frailty as an argument (the article uses 0.5;
the main setting here is 1) and the true frailty kept. Each patient has a
normal frailty `b` on the log hazard of every gap (Weibull, shape 1.2; age
0.3 per 10 years, sex 0.3, episode number 0.25 per episode), which also
shifts the biomarker's random intercept by `0.8 b`. The biomarker's
trajectory in an episode depends on how long the episode lasts, up to 12
months (see below). Whether an episode ends in death depends on its length,
age and the episode number, not on the frailty. The true frailty is log-normal, so the gamma frailty of the fit is
misspecified. Training patients are followed for 6-12 months (at most 12
episodes); test patients are new patients followed without end, and
predicted for at their 2nd or 3rd discharge: the number of readmissions and
death in the next 6 months, and the next event within 1 month.

For `eval4.R`, `dgp.R` also takes `frailty_dist = "gamma"` (the gap hazard is
multiplied by `Z ~ gamma` with mean 1 and variance `frailty_sd`, and `b = log
Z`: the model of the fit is then right) and `link`, the biomarker's shift per
unit of `b` (0.8 above; 0 for a biomarker that does not depend on the
frailty).

The gap's effect on the biomarker stops growing at 12 months, the longest
follow-up. No episode longer than that is seen to end in the training data,
so nothing there says what its labs look like: `fitBJM()` takes them to look
like those of an episode that ends at the last follow-up time ("Beyond the
follow-up" in `?fitBJM`), and the cap makes that true. Before the cap the
effect grew without limit, and the test patients whose next gap was longer
than 12 months had labs unlike any the models were fit to. The cap leaves
the training data as they were, except the labs of the episodes still open
at the end of follow-up, which only `fitBJM()` uses: every episode seen to
end is at most 12 months long. The results of `eval4.R` below are on the
capped data. Those of `eval2.R`, `eval3.R`, `baseline.R`, `frailty_eval.R`
and `true_check.R` were simulated before the cap; the Cox coefficients
(`cox_bias.R`, and the coefficients in every table) do not depend on it.

## Scripts

Run from this directory with BJM from this branch installed; set
`OPENBLAS_NUM_THREADS=1` when running several processes in parallel.

- `dgp.R`, `count_eval.R`: the simulation, and the shared fitting and
  scoring code (`fit_models()`, `make_test()`, `score()`).
- `eval4.R`: the frailty in both sub-models (`shared`) against no frailty
  (`current`), the frailty in the survival sub-model only (`frailty`) and the
  true log frailty `b` among both sub-models' covariates (`oracle`), in six
  settings (see below); 2000 training and 2000 test patients per replicate.
  `Rscript eval4.R <setting> <replicate> current,frailty,shared,oracle`, one
  process per replicate (`S0`: without `oracle`). A tag and a training size
  as 4th and 5th arguments fit fewer patients:
  `Rscript eval4.R S5 <replicate> current,frailty,shared n300 300` writes
  `results/eval4_S5_r<replicate>_n300.rds`. These four fit the biomarker
  model with `longitudinalSub()` to the episodes that ended in an event;
  the arms `current_em`, `frailty_em`, `shared_em` and `oracle_em` fit the
  same models with `fitBJM()` to every episode, the open ones included:
  `Rscript eval4.R S1 <replicate> current_em,frailty_em,shared_em,oracle_em em`
  (`results/eval4_S1_r<replicate>_em.rds`; `n300em 300` for 300 patients).
  `gaphist_em` puts the article's gap-history covariates
  (`first + mean_log_gap`) in both formulas of the survival sub-model instead
  of a frailty, and `gaphist_both_em` also in the longitudinal sub-model
  (S1 only). The predictions are those of `predict()` for a `fitBJM()` fit:
  `predictRecurrentCount()` and `predictRisk()` with the fit's sub-models.
- `em_bias.R`: whether `fitBJM()`'s EM with `frailty(id)` is unbiased when
  its model is right (the backward model, with a gamma frailty), against
  `fitBJM()` without the frailty and `longitudinalSub()` on the episodes
  that ended. `Rscript em_bias.R > results/em_bias.txt`.
- `summarize4.R`: tables from `results/eval4_*.rds`
  (`results/eval4_summary.txt`).
- `true_check.R`: in setting S3, where the fit's model is right, the
  next-event predictions of `eval4.R`'s shared frailty against those of the
  true model (every parameter at its true value) for the same test patients.
  `Rscript true_check.R S3 <replicate>` (`results/true_S3_r1.rds` to
  `r6.rds`).
- `cox_bias.R`: Cox coefficients without a frailty, with the gap-history
  covariates of the article, and with a gamma or a Gaussian frailty (500
  patients, 20 replicates, frailty SD 1 and 0.5). `Rscript cox_bias.R`.
- `baseline.R`: count calibration of BJM 0.3.2's two options, no frailty and
  the gap-history covariates (500 training and 1000 test patients).
  `Rscript baseline.R <sd> <reps>`.
- `frailty_eval.R`: the same with the frailty: with the earlier episodes
  attached by `updateFrailty()`, without them, and as BJM 0.3.2 used a
  `frailty(id)` term (the baseline hazard of `survival::basehaz()`, no
  frailty distribution). `Rscript frailty_eval.R <sd> <reps> [all]`.
- `eval2.R`: the main study, 2000 training and 2000 test patients:
  calibration of the expected count (raw, and corrected for the Monte Carlo
  noise of the predictions), discrimination, the next event within 1 month
  from `predictRisk()`, and the Cox coefficients.
  `Rscript eval2.R <sd> <n_train> <reps> <n_test> <tag>`, here
  `Rscript eval2.R 1 2000 1:3 2000 sd1_a` (and `4:6 ... sd1_b`, and the
  same with `0`).
- `summarize2.R`: tables from `eval2_*.rds`.
- `eval3.R`: follow-up to `eval2.R` with the gap-history covariates also in
  the longitudinal sub-model (same seeds, so it pairs with `eval2.R`).
  `Rscript eval3.R 1 2000 <rep> 2000 sd1_r<rep>`, one process per replicate.
- `summarize3.R`: `eval3.R` against `eval2.R`, replicate by replicate.

## Results

The results of `eval4.R` are on the capped data; those from the main
study on were simulated before the cap (see the data-generating process).

### The frailty in both sub-models (`eval4.R`, `results/eval4_*.rds`)

2000 training and 2000 new test patients, 12 replicates per setting, on the
capped data, with the measures of the main study below (the count's
calibration slope corrected for Monte Carlo noise); tables in
`results/eval4_summary.txt`. Replicates 1-6 of S1 have the seeds of the
main study. Four fits of each training sample:

- `current`: no frailty (BJM 0.3.2);
- `frailty`: the gamma frailty in the survival sub-model, with
  `updateFrailty()`;
- `shared`: also `frailty_score` in the longitudinal sub-model;
- `oracle`: the true log frailty `b` among both sub-models' covariates,
  which no real analysis can do.

Each is fit two ways. With `fitBJM()` (the arms ending in `_em`), as the
recurrent-events article does: both sub-models are fit to every episode,
the ones still open at the end of follow-up averaged over their unknown
length (and, with `frailty(id)`, over the patient's frailty). And to the
episodes that ended ("events only"): the longitudinal sub-model by
`longitudinalSub()` on the episodes that ended in an event
(`longitudinalSub(frailty = )` for `shared`), the survival sub-model by
`survivalSub()`, the same as in `fitBJM()`. In S1, two more `fitBJM()` fits
put the article's gap-history covariates (`first + mean_log_gap`) in both
formulas of the survival sub-model instead of a frailty (`gaphist`), and
also in the longitudinal sub-model (`gaphist_both`).

| Setting | Frailty | Biomarker's shift per unit of `b` |
|---|---|---|
| S1 | log-normal, SD 1 (the main study's) | 0.8 |
| S2 | log-normal, SD 1 | 0 |
| S3 | gamma, variance 0.7 (the fit's model) | 0.8 |
| S4 | gamma, variance 0.7 | 0 |
| S5 | log-normal, SD 0.5 (the article's example data) | 0.8 |
| S0 | none | |

#### With `fitBJM()`

Calibration slopes at the 2nd / 3rd discharge, mean over replicates
(standard errors of the means: 0.01-0.03 / 0.03-0.06 for the count,
0.02-0.04 / 0.02-0.05 for the next event):

| Setting | | `current` | `frailty` | `shared` | `oracle` |
|---|---|---|---|---|---|
| S1 | expected count | 0.82 / 0.91 | 0.92 / 1.07 | 0.94 / 0.99 | 0.98 / 0.98 |
| S1 | next event | 0.77 / 0.80 | 1.06 / 1.31 | 0.88 / 0.94 | 0.99 / 0.99 |
| S2 | expected count | 1.04 / 1.05 | 0.98 / 1.02 | 0.99 / 1.00 | 0.98 / 0.98 |
| S2 | next event | 0.99 / 1.06 | 1.01 / 1.05 | 1.01 / 1.05 | 0.99 / 0.99 |
| S3 | expected count | 0.91 / 0.93 | 0.93 / 1.02 | 0.96 / 1.02 | 0.96 / 1.04 |
| S3 | next event | 0.99 / 0.96 | 1.07 / 1.15 | 0.94 / 0.95 | 0.96 / 0.97 |
| S4 | expected count | 1.01 / 1.06 | 0.97 / 1.04 | 0.97 / 1.03 | 0.96 / 1.04 |
| S4 | next event | 0.96 / 0.95 | 0.96 / 0.96 | 0.96 / 0.95 | 0.96 / 0.97 |
| S5 | expected count | 0.92 / 0.87 | 0.90 / 0.89 | 0.98 / 0.91 | 1.00 / 0.96 |
| S5 | next event | 0.96 / 0.88 | 0.97 / 0.95 | 0.94 / 0.91 | 0.98 / 0.97 |
| S0 | expected count | 0.98 / 1.01 | 0.98 / 1.00 | 0.98 / 0.97 |  |
| S0 | next event | 0.95 / 1.02 | 0.95 / 1.02 | 0.95 / 1.02 |  |

Paired differences (standard error), 2nd / 3rd discharge:

| Setting | `shared` - `frailty`: expected count | next event | `shared` - `oracle`: expected count | next event |
|---|---|---|---|---|
| S1 | +0.017 (0.010) / -0.080 (0.025) | -0.180 (0.013) / -0.369 (0.019) | -0.043 (0.018) / +0.010 (0.028) | -0.110 (0.032) / -0.051 (0.039) |
| S2 | +0.011 (0.004) / -0.019 (0.012) | -0.003 (0.001) / -0.006 (0.003) | +0.007 (0.009) / +0.022 (0.017) | +0.021 (0.016) / +0.053 (0.014) |
| S3 | +0.033 (0.012) / +0.001 (0.016) | -0.129 (0.009) / -0.203 (0.023) | -0.000 (0.014) / -0.017 (0.030) | -0.023 (0.025) / -0.018 (0.026) |
| S4 | +0.004 (0.004) / -0.005 (0.013) | -0.002 (0.001) / -0.004 (0.002) | +0.008 (0.006) / -0.007 (0.018) | -0.004 (0.013) / -0.011 (0.010) |
| S5 | +0.077 (0.009) / +0.027 (0.021) | -0.038 (0.005) / -0.033 (0.008) | -0.016 (0.018) / -0.050 (0.031) | -0.049 (0.022) / -0.052 (0.028) |
| S0 | -0.001 (0.004) / -0.023 (0.014) | +0.000 (0.000) / +0.000 (0.000) |  |  |

- When the biomarker depends on the frailty (S1, S3, S5), `frailty` spread
  the next-event risks too little (S1 1.06 / 1.31, S3 1.07 / 1.15).
  `shared` calibrated them about as `oracle` did with the gamma frailty of
  the fit (S3), a little too spread in S5 (0.94 / 0.91, `oracle` 0.98 /
  0.97), and too spread at the 2nd discharge with the strong log-normal
  frailty of S1 (0.88 / 0.94, `oracle` 0.99 / 0.99; see the comparison
  with the events-only fits below). Its expected counts were at least as
  well calibrated as `frailty`'s, and about as well as `oracle`'s.
- S3, where the fit's model is right: `shared`'s next-event slopes (0.94 /
  0.95) were a little below `oracle`'s (0.96 / 0.97). Before the cap,
  `true_check.R` predicted the test patients of replicates 1-6 with every
  parameter of the shared-frailty model at its true value: slopes 0.93 (SE
  0.04) / 0.94 (0.05), against 0.91 / 0.91 for the events-only fit (paired
  difference -0.016 (0.014) / -0.027 (0.021)). Knowing only the earlier gaps
  and one episode's labs, not the frailty, the true model itself is that far
  from 1 on these test samples; the fit loses next to nothing.
- When the biomarker does not depend on the frailty (S2, S4), the
  coefficient of `frailty_score` was -0.02 to 0.10, and `shared` predicted
  as `frailty` did (paired differences in the slopes within 0.02).
- AUCs (2+ readmissions, death in 6 months, next event): `shared` higher
  than `frailty` or within 0.01 of it everywhere. In S1 0.64 / 0.61,
  0.76 / 0.78 and 0.71 / 0.69, against 0.62 / 0.61, 0.73 / 0.77 and
  0.71 / 0.69 (`current` 0.59 / 0.57, 0.69 / 0.68 and 0.66 / 0.62; `oracle`
  0.72 / 0.65, 0.84 / 0.87 and 0.84 / 0.79).
- Fits: the Cox coefficients of `frailty` and `shared` were within 8% of
  the truth in S1-S5 (`current`: age and sex 34-42% too small in S1 and
  S3, 16-19% in S5). The coefficient of `frailty_score` (truth 0.8 per unit
  of `b`) was 0.81-1.01 in S1, 0.71-0.97 in S3 and 0.58-1.22 in S5, where
  the frailty's variance came out at 0.14-0.31; `oracle`'s coefficient of
  `b` was 0.76-0.86. `shared`'s gap effect on the biomarker (truth 0.4) was
  0.403 in S3 and 0.408 in S5 (`oracle` 0.400-0.401), but 0.459 in S1; its
  corrected random-intercept variance (truth 0.25) 0.221, 0.241 and 0.197
  (0.446, 0.347 and 0.452 before the correction), all by the `exact`
  correction.
- S0, no frailty: the frailty's variance came out at 5e-5 or less in 6
  replicates, and at 0.0013-0.0024 in the others. In those 6, `fitBJM()`
  left `frailty_score` out before the fit, with its warning (the score's
  variance over the grouping units, times their number, was below theta).
  In the others the score's coefficient was noise (-4.8 to 3.6) and its
  correction took at most 15% of the random intercept's variance. The
  next-event predictions were those of `frailty` (slopes within 0.002); the
  expected counts' slopes differed by at most 0.03 at the 2nd discharge,
  but at the 3rd by up to -0.15 (with the coefficient at -4.8; -0.023
  (0.014) on average over the 12 replicates). All three were calibrated
  (slopes 0.95-1.02), and the Cox coefficients right (age 0.030, sex 0.30,
  episode 0.25). Before these checks existed, the events-only fit's
  coefficient of the score came out at 448 and 122 in replicates 2 and 3,
  where the next-event slope was then 1.40-1.77 and its AUC 0.67 instead of
  0.81; and in replicate 8 (theta 5e-7, the score nearly constant) the fit
  failed.
- The gap history instead of a frailty (S1): in the survival sub-model
  only (`gaphist`), the slopes of the expected count were 0.91 / 1.13 and
  of the next event 1.01 / 1.22, against 0.92 / 1.07 and 1.06 / 1.31 for
  `frailty` (paired differences in the next-event slope -0.050 (0.013) /
  -0.096 (0.018)). Also in the longitudinal sub-model (`gaphist_both`),
  0.84 / 1.02 and 0.88 / 1.11 (minus `gaphist`: count -0.063 (0.006) /
  -0.104 (0.014), next event -0.131 (0.012) / -0.109 (0.019)), against
  0.94 / 0.99 and 0.88 / 0.94 for `shared`. `shared` discriminated death in
  6 months better (AUC 0.76 / 0.78 against 0.74 / 0.76; paired difference
  +0.018 (0.003) / +0.022 (0.006)), the rest within 0.02. The Cox
  coefficients of age and sex stayed 45-48% too small, and the effect of
  the episode number 12% too large.
- Every `fitBJM()` fit converged, in 21-195 EM iterations (a median of
  33-38 s per fit, four processes sharing four cores; the 72 fits of 300
  patients 3-9 s).
  Time per call for the 640-1340 test patients at a discharge: the
  expected counts (200 paths) 35-85 s without a frailty, 7-18 s with
  `frailty` and 3-15 s with `shared` (10th to 90th percentiles; with a
  frailty, the later episodes are drawn by inverting the baseline
  cumulative hazard); the next-event risks 1-8 s. In the frailty fit of the
  survival sub-model, `survival::coxph()` warned that its inner loop had
  not converged in some iterations ("Inner loop failed to coverge"), in 11
  of the 12 training samples of S1 and S2 (which share their gaps), 4 of S0
  and 8 of S1 with 300 patients; `results/eval4_summary.txt` lists them.

#### `fitBJM()` against the fit to the episodes that ended

Calibration slopes of the events-only fits, 2nd / 3rd discharge:

| Setting | | `current` | `frailty` | `shared` | `oracle` |
|---|---|---|---|---|---|
| S1 | expected count | 0.85 / 0.98 | 0.94 / 1.09 | 0.96 / 0.98 | 0.98 / 0.98 |
| S1 | next event | 0.85 / 0.91 | 1.15 / 1.38 | 0.96 / 1.02 | 0.99 / 1.00 |
| S2 | expected count | 1.04 / 1.05 | 0.98 / 1.01 | 0.98 / 1.01 | 0.98 / 0.98 |
| S2 | next event | 0.99 / 1.06 | 1.01 / 1.06 | 1.01 / 1.05 | 0.99 / 1.00 |
| S3 | expected count | 0.91 / 0.96 | 0.92 / 1.05 | 0.98 / 1.02 | 0.97 / 1.04 |
| S3 | next event | 0.97 / 0.94 | 1.05 / 1.13 | 0.94 / 0.95 | 0.97 / 0.97 |
| S4 | expected count | 1.01 / 1.06 | 0.97 / 1.03 | 0.97 / 1.04 | 0.97 / 1.04 |
| S4 | next event | 0.96 / 0.95 | 0.96 / 0.96 | 0.96 / 0.96 | 0.97 / 0.97 |
| S5 | expected count | 0.92 / 0.88 | 0.90 / 0.88 | 0.98 / 0.94 | 0.99 / 0.97 |
| S5 | next event | 0.97 / 0.90 | 0.99 / 0.96 | 0.95 / 0.93 | 0.98 / 0.97 |
| S0 | expected count | 0.98 / 0.99 | 0.97 / 0.99 | 0.98 / 0.99 |  |
| S0 | next event | 0.95 / 1.02 | 0.95 / 1.02 | 0.95 / 1.02 |  |

Paired differences, `fitBJM()` minus events only, in the next-event slope
(standard error), 2nd / 3rd discharge:

| Setting | `current` | `frailty` | `shared` | `oracle` |
|---|---|---|---|---|
| S1 | -0.085 (0.002) / -0.106 (0.007) | -0.096 (0.003) / -0.062 (0.006) | -0.079 (0.002) / -0.071 (0.004) | -0.001 (0.001) / -0.001 (0.001) |
| S2 | +0.000 (0.001) / -0.000 (0.002) | -0.002 (0.001) / -0.002 (0.001) | -0.002 (0.001) / -0.003 (0.002) | -0.001 (0.001) / -0.001 (0.001) |
| S3 | +0.014 (0.004) / +0.015 (0.003) | +0.017 (0.004) / +0.018 (0.003) | +0.001 (0.005) / +0.001 (0.005) | -0.002 (0.002) / -0.002 (0.002) |
| S4 | -0.001 (0.002) / -0.001 (0.002) | -0.002 (0.002) / -0.002 (0.002) | -0.002 (0.002) / -0.002 (0.002) | -0.002 (0.002) / -0.002 (0.002) |
| S5 | -0.016 (0.002) / -0.016 (0.002) | -0.016 (0.002) / -0.018 (0.002) | -0.012 (0.002) / -0.012 (0.002) | -0.000 (0.001) / +0.000 (0.001) |
| S0 | -0.000 (0.001) / -0.001 (0.002) | -0.000 (0.001) / -0.001 (0.002) | -0.000 (0.001) / -0.001 (0.001) |  |

- With the gamma frailty of S3, the two predicted alike (`shared`: +0.001
  (0.005) / +0.001 (0.005) in the next-event slope) and fit alike
  (`shared`'s gap effect 0.403 against 0.404, the score's coefficient
  0.71-0.97 against 0.72-0.98). `current` and `frailty`, whose biomarker
  model misses the frailty, had next-event slopes 0.014-0.018 higher with
  `fitBJM()`.
- With the strong log-normal frailty of S1, `fitBJM()` spread the
  next-event risks more for every fit but `oracle`: slopes 0.06-0.11 lower.
  Fit to every episode, a biomarker model that misses part of what links
  the labs to the gap -- the frailty, or with `frailty_score` the part of
  the log-normal frailty the gamma frailty's score does not capture --
  estimated a larger gap effect than fit to the episodes that ended:
  0.226 against 0.182 without the score, 0.459 against 0.430 with it
  (truth 0.4; `oracle` 0.401 both ways). So in S1 `shared` calibrated the
  next event better when fit to the episodes that ended (0.96 / 1.02,
  `oracle` 0.99 / 1.00); its expected counts were calibrated either way
  (0.94 / 0.99 and 0.96 / 0.98).
- With the article's milder log-normal frailty (S5), `fitBJM()`'s
  next-event slopes were 0.012-0.018 lower than the events-only fits'
  (standard errors of the paired differences 0.002), `oracle`'s the same;
  the expected counts' slopes differed by at most 0.03.
- Without a frailty in the biomarker (S0, S2, S4), the two agreed: the
  next-event slopes within 0.003, the expected counts' within 0.03.
- The cap changed the events-only results little: the training data are the
  same, and the test patients differ only in the labs before a next gap of
  more than 12 months. The mean slopes over the 12 replicates moved by at
  most 0.010 for the next event and 0.03 for the expected count (with 300
  training patients too); in a single replicate, by up to 0.02 and 0.17,
  and the next-event AUCs by at most 0.001.

#### The open episode's frailty score

For an episode still open at the end of follow-up, `fitBJM()` gives
`frailty_score` the patient's expected log frailty given each length the
EM averages over, and averages its error variance the same way for the
correction. A first version gave the open episode the patient's expected
log frailty given the episodes as seen, the open one censored, whatever its
length. The two were compared on the same data, replicates 1-3 of S1 and
S3, against `longitudinalSub()` on the episodes that ended (the scripts are
not kept). They predicted alike: the next-event slopes differed by at most
0.016, the AUCs by less than 0.001. With the gamma frailty of the fit (S3),
the first version underestimated the gap's effect on the biomarker (0.389,
against 0.405 for both the final version and `longitudinalSub()`; truth
0.4) and the coefficient of the score (0.84, against 0.90 for both).

### 300 training patients (`results/eval4_S*_r*_n300em.rds`, `_n300.rds`)

S5 (the article's example data, which has 300 patients) and S1, 12
replicates each, with 300 training patients instead of 2000 and the same
test patients; `current`, `frailty` and `shared`, with `fitBJM()` and
events only:

```
Rscript eval4.R S5 <replicate> current_em,frailty_em,shared_em n300em 300
Rscript eval4.R S5 <replicate> current,frailty,shared n300 300
```

Calibration slopes at the 2nd / 3rd discharge:

| Setting | Fit | | `current` | `frailty` | `shared` |
|---|---|---|---|---|---|
| S1 | `fitBJM()` | expected count | 0.76 / 0.77 | 0.85 / 0.97 | 0.89 / 0.93 |
| S1 | `fitBJM()` | next event | 0.74 / 0.76 | 0.99 / 1.24 | 0.83 / 0.92 |
| S1 | events only | expected count | 0.79 / 0.81 | 0.88 / 0.98 | 0.91 / 0.94 |
| S1 | events only | next event | 0.82 / 0.86 | 1.09 / 1.31 | 0.92 / 1.00 |
| S5 | `fitBJM()` | expected count | 0.88 / 0.80 | 0.87 / 0.83 | 0.92 / 0.85 |
| S5 | `fitBJM()` | next event | 0.95 / 0.88 | 0.97 / 0.93 | 0.93 / 0.89 |
| S5 | events only | expected count | 0.87 / 0.81 | 0.88 / 0.82 | 0.93 / 0.85 |
| S5 | events only | next event | 0.97 / 0.89 | 0.99 / 0.95 | 0.94 / 0.90 |

Paired `shared` minus `frailty` with `fitBJM()`: S1 count +0.037 (0.013) /
-0.047 (0.017), next event -0.161 (0.027) / -0.320 (0.033); S5 count
+0.042 (0.008) / +0.022 (0.018), next event -0.043 (0.008) / -0.041
(0.010). Events only: S1 count +0.024 (0.014) / -0.045 (0.018), next event
-0.175 (0.030) / -0.312 (0.033); S5 count +0.057 (0.011) / +0.032 (0.013),
next event -0.048 (0.008) / -0.046 (0.010).

- The slopes were lower than with 2000 training patients, from the noise in
  the estimates, but the three fits compared as they did with 2000, and so
  did the two ways of fitting: `fitBJM()`'s next-event slopes were
  0.07-0.10 lower than the events-only fits' in S1 and 0.013-0.019 lower in
  S5 (standard errors of the paired differences 0.004-0.012), the expected
  counts' within 0.05.
- The frailty's variance and the coefficient of `frailty_score` were
  rougher. In S5 the variance came out at 0.003-0.58 (with 2000 patients
  0.14-0.31) and the coefficient at 0.43-1.36 (0.58-1.22), the one low when
  the other was high (correlation -0.78; -0.91 with 2000): the coefficient
  is per unit of the fitted log frailty. Their product, the coefficient
  times the standard deviation of the fitted log frailty
  (`sqrt(trigamma(1 / theta))`), was 0.35-0.59 (0.35-0.48; truth
  0.8 x 0.5 = 0.4). The article's example (variance 0.089, coefficient
  2.07) gives 0.63. In replicate 11 the variance came out at 0.0034 and the
  coefficient at 25.7; `fitBJM()` left the score out after the fit, with
  its warning, as its correction would have taken more than 99% of the
  random intercept's variance. In S1 the variance was 0.60-1.01 and the
  coefficient 0.70-1.11.
- Cox coefficients with `frailty`, S1: age 0.031, sex 0.26, episode 0.25
  (`current` 0.020, 0.17 and 0.35).

### Main study (`eval2.R`, `results/eval2_*.rds`)

2000 training and 2000 new test patients, 6 replicates; mean over replicates
(standard error). Count: the number of readmissions in the 6 months after the
2nd / 3rd discharge (about 1220 / 780 test patients reach it); its calibration
slope is the observed count regressed on the expected count, corrected for the
Monte Carlo noise of the 200 simulated paths per patient (`slope_mc`; the raw
slope is 0.04-0.11 lower). Next event: readmission within 1 month, from
`predictRisk()`; logistic calibration slope.

Frailty SD 1:

| | no frailty (BJM 0.3.2) | gap-history covariates | gamma frailty + `updateFrailty()` |
|---|---|---|---|
| age (truth 0.03 per year) | 0.018 (-41%) | 0.016 (-46%) | 0.030 (-1%) |
| sex (truth 0.3) | 0.18 (-40%) | 0.17 (-44%) | 0.33 (+9%) |
| episode (truth 0.25) | 0.34 (+36%) | 0.28 (+11%) | 0.24 (-2%) |
| count: calibration slope, 2nd discharge | 0.84 (0.04) | 0.90 (0.05) | 0.93 (0.04) |
| count: calibration slope, 3rd discharge | 0.96 (0.07) | 1.15 (0.10) | 1.09 (0.10) |
| count: AUC of 2+ readmissions, 2nd / 3rd | 0.58 / 0.58 | 0.62 / 0.60 | 0.61 / 0.61 |
| count: AUC of death in 6 months, 2nd / 3rd | 0.69 / 0.70 | 0.74 / 0.76 | 0.73 / 0.77 |
| next event: calibration slope, 2nd / 3rd | 0.88 / 0.99 | 1.15 / 1.45 | 1.22 / 1.49 |
| next event: AUC, 2nd / 3rd | 0.67 / 0.63 | 0.72 / 0.69 | 0.72 / 0.71 |

Paired difference in the count's calibration slope, frailty minus no frailty:
+0.087 (0.017) at the 2nd discharge, +0.13 (0.07) at the 3rd; frailty minus
gap history: +0.03 (0.04) and -0.06 (0.04).

Frailty SD 0 (no frailty to model, a check of the evaluation): all three gave
the same coefficients (age 0.030, sex 0.29, episode 0.25), count calibration
slopes of 0.97-0.99 at the 2nd and 1.02-1.05 at the 3rd discharge (standard
error 0.02-0.03), and next-event slopes of 0.96-0.97 and 1.02.

With the history in the survival sub-model (either way), the next-event
predictions ranked patients better but were too moderate (slope 1.2-1.5). In
this simulation the biomarker depends on the frailty (its random intercept
shifts by `0.8 b`), so given the episode's length it still depends on the
history, which the longitudinal sub-model leaves out.

### History also in the longitudinal sub-model (`eval3.R`, `results/eval3_*.rds`)

The same 6 replicates (paired with `eval2.R`) with `first + mean_log_gap` also
among the longitudinal sub-model's covariates (`_longhist`); tables in
`results/eval3_summary.txt`. At the 2nd / 3rd discharge:

| | no frailty | gap history | gamma frailty |
|---|---|---|---|
| next event: calibration slope, history in the survival sub-model only | 0.88 / 0.99 | 1.15 / 1.45 | 1.22 / 1.49 |
| next event: calibration slope, history also in the longitudinal sub-model | 0.98 / 1.14 | 0.97 / 1.26 | 1.03 / 1.26 |
| next event: AUC, survival only -> also longitudinal | 0.67 -> 0.71 / 0.63 -> 0.66 | 0.72 -> 0.72 / 0.69 -> 0.69 | 0.72 -> 0.73 / 0.71 -> 0.71 |
| count: calibration slope, survival only | 0.84 / 0.96 | 0.90 / 1.15 | 0.93 / 1.09 |
| count: calibration slope, also longitudinal | 0.90 / 1.03 | 0.83 / 1.06 | 0.87 / 1.02 |

("No frailty" with the history in the longitudinal sub-model only.) For the
frailty, the history in the longitudinal sub-model lowered the next-event
slope by 0.19 (SE 0.02) and 0.23 (0.01), and the count's slope by 0.06 (0.01)
and 0.07 (0.02): the next event was then calibrated at the 2nd discharge, but
the expected count was more extreme there (0.87, against 0.98 with no frailty
to model). No version was calibrated for both at once.

### Cox coefficients, 500 patients (`cox_bias.R`, `results/cox_bias.txt`)

Mean relative bias over 20 replicates (Monte Carlo SE about 4-5 points);
truth 0.3 per 10 years of age, 0.3 for sex, 0.25 per episode.

| Frailty SD | Survival sub-model | age | sex | episode |
|---|---|---|---|---|
| 1 | no frailty (BJM 0.3.2) | -46% | -42% | +36% |
| 1 | gap-history covariates | -52% | -44% | +10% |
| 1 | gamma frailty | -9% | +8% | -3% |
| 1 | Gaussian frailty | -13% | -2% | +1% |
| 0.5 | no frailty (BJM 0.3.2) | -17% | -21% | +20% |
| 0.5 | gap-history covariates | -20% | -23% | +12% |
| 0.5 | gamma frailty | +3% | -1% | +1% |
| 0.5 | Gaussian frailty | +2% | -2% | 0% |

### Expected counts, 500 training and 1000 test patients (`baseline.R`, `frailty_eval.R`)

Calibration slope of the expected number of readmissions in 6 months
(observed count regressed on it, not corrected for Monte Carlo noise; mean
over 5 replicates), at the 2nd / 3rd discharge.

| Survival sub-model | SD 1 | SD 0.5 | SD 0 |
|---|---|---|---|
| no frailty (BJM 0.3.2) | 0.89 / 0.61 | 0.86 / 0.83 | 0.89 / 0.79 |
| gap-history covariates | 0.90 / 0.86 | 0.89 / 0.80 | 0.89 / 0.78 |
| gamma frailty + `updateFrailty()` | 0.97 / 0.84 | 0.87 / 0.77 | 0.90 / 0.74 |
| gamma frailty, earlier episodes not attached | 0.86 / 0.47 | 0.84 / 0.77 | 0.89 / 0.78 |
| gamma frailty as BJM 0.3.2 used it | 0.93 / 0.59 | 0.88 / 0.79 | 0.88 / 0.80 |

With 500 training patients and 200 simulated paths per patient, even the
correct model's slope is about 0.9 / 0.78 (SD 0: no frailty to model), from
estimation and Monte Carlo noise; hence the larger main study, with the
slope also corrected for the Monte Carlo noise. "As BJM 0.3.2 used it" is
the frailty fit with the baseline hazard of `survival::basehaz()` (without
the frailties) and no frailty distribution: its predictions were too low
(1.41 against 1.51 observed at the 2nd discharge, SD 1).
