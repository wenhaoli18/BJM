# Cross-validation of `fitBJM()` on `pbc3`

Kept outside the package build (see `.Rbuildignore`).

- `run.R` -- one fold of a 5-fold cross-validation (folds drawn with
  `set.seed(1000 + repetition)`): three biomarkers (`serBilir`, `albumin`,
  `prothrombin`, random intercept and slope in `year`), survival sub-model
  `Surv(years, status3) ~ age + sex`, transplantation competing with death
  (`status4 ~ years + age + sex`), and in each biomarker's mean the
  event-time effect `G(T)` and its interactions with `year` and `status4`.
  At landmarks 1, 2 and 3 years every test patient still event-free gets a
  predicted 3-year risk of death from the visits up to the landmark.
  `Rscript run.R <repetition> <fold> <output directory>`
- `summarize.R` -- over the out-of-fold predictions of each repetition:
  mean predicted risk over the Aalen-Johansen cumulative incidence of death
  among the patients event-free at the landmark, and the IPCW time-dependent
  AUC and Brier score of `performancePlot()`; then the mean and standard
  deviation over the repetitions. `Rscript summarize.R <output directory>`
- `results/by_repetition.csv`, `results/summary.csv` -- 10 repetitions x 5
  folds (the per-fold predictions, `cv_r*_f*.rds`, are not kept).

Models:

| model | fit | `G(T)` |
|---|---|---|
| `usual_lin`, `usual_exp5` | `survivalSub()` + `longitudinalSub()` on the training patients with an event | `years`, `I(exp(-years/5))` |
| `em_lin`, `em_exp5`, `em_ns` | `fitBJM()` (exact EM; event time capped at the last follow-up) | `years`, `I(exp(-years/5))`, `splines::ns(years, knots = c(2, 5))` |
| `sem_exp5` | `fitBJM(method = "sem")` | `I(exp(-years/5))` |
| `sem_exp5_nocap` | `fitBJM(method = "sem", event_time_cap = Inf)`, the setting of the article's earlier table | `I(exp(-years/5))` |

## Results (10 repetitions)

Predicted / observed 3-year cumulative incidence of death (SD over the
repetitions 0.010-0.018):

| model | landmark 1 | 2 | 3 |
|---|---|---|---|
| `usual_lin` | 1.04 | 1.11 | 1.18 |
| `usual_exp5` | 0.97 | 1.03 | 1.00 |
| `em_lin` | 0.83 | 0.87 | 0.79 |
| `em_exp5` | 0.95 | 1.00 | 0.99 |
| `em_ns` | 0.93 | 1.00 | 0.98 |
| `sem_exp5` | 0.96 | 1.01 | 0.99 |
| `sem_exp5_nocap` | 0.95 | 1.00 | 0.96 |

The observed incidence (0.18, 0.20, 0.16; 290, 278, 245 patients at risk)
has a standard error of 12-15% of its value, the same for every model: the
differences between models, on the same patients, are much more precise
than any one ratio.

AUC 0.906-0.913 at landmarks 1-2 for every model; at landmark 3, 0.849-0.850
for the events-only fits and 0.856-0.860 for `fitBJM()`. Brier scores
0.085-0.087, 0.094-0.097 and 0.097-0.099.

Fit time per fold: `fitBJM()` 5 s (`exp5`, 74 EM iterations on average) to
9 s (`ns`), stochastic EM 27 s, events only 0.5 s. No fit failed, and every
EM converged.

- With the events only and `years` linear (the usual fit) risks are
  overestimated, increasingly so at later landmarks.
- `fitBJM()` with a bounded (`exp(-T/5)`) or spline event-time effect is
  calibrated; exact EM and stochastic EM agree.
- `fitBJM()` with `years` linear underestimates. The biomarkers do not
  change linearly with the time to the event, and on the full data the
  observed-data log-likelihood (`fit$loglik`) is about 20 units lower than
  with `exp(-T/5)` at the same number of parameters.
- On `pbc3` the bounded form alone corrects the mean risk of the events-only
  fit too. In the simulation (`../censored-em`) it did the same
  (predicted/true 1.03, 1.02, 1.07), but its correlation with the true risk
  fell to 0.66 at landmark 3, against 0.87-0.97 for the EM fits.
