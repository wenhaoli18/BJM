# Simulation study for the frailty in the recurrent-event extension (experimental)

Kept outside the package build (see `.Rbuildignore`). Checks two problems of
the recurrent-event extension of BJM 0.3.2 when patients have a frailty that
the covariates do not capture, and the fix: a gamma frailty in the survival
sub-model (`Surv(gap, event_any) ~ ... + frailty(id)`), `updateFrailty()`,
and the frailty-aware `predictRisk()` / `predictRecurrentCount()`.

1. The Cox coefficients of a survival sub-model without the frailty are
   attenuated, and the effect of the episode number is inflated by the
   selection of frail patients into later episodes.
2. `predictRecurrentCount()`'s expected counts are too extreme (calibration
   slope well below 1), most at later discharges.

## Data-generating process

`dgp.R` is the simulation of `vignettes/articles/recurrent-events.Rmd`, with
the standard deviation of the frailty as an argument (the article uses 0.5;
the main setting here is 1) and the true frailty kept. Each patient has a
normal frailty `b` on the log hazard of every gap (Weibull, shape 1.2; age
0.3 per 10 years, sex 0.3, episode number 0.25 per episode), which also
shifts the biomarker's random intercept by `0.8 b`. Whether an episode ends
in death depends on its length, age and the episode number, not on the
frailty. The true frailty is log-normal, so the gamma frailty of the fit is
misspecified. Training patients are followed for 6-12 months (at most 12
episodes); test patients are new patients followed without end, and
predicted for at their 2nd or 3rd discharge: the number of readmissions and
death in the next 6 months, and the next event within 1 month.

## Scripts

Run from this directory with BJM from this branch installed; set
`OPENBLAS_NUM_THREADS=1` when running several processes in parallel.

- `dgp.R`, `count_eval.R`: the simulation, and the shared fitting and
  scoring code (`fit_models()`, `make_test()`, `score()`).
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
