# Simulation study for interval-censored `fitBJM()`

Kept outside the package build (see `.Rbuildignore`).

- `dgm.R`: the data-generating model of the interval-censoring article.
  - 300 subjects; Weibull PH event times with `x`.
  - Visits every 1–3 years, with follow-up ending uniformly on (4, 15) years. About 38% are right-censored.
  - `y = 1 + 0.3 t - 0.2 T + 0.4 x + random intercept and slope + noise`, measured at the visits before the event.
- `run.R`: one replicate, `Rscript run.R <seed>` (main design) or `Rscript run.R <seed> cr`.
  - The `cr` design uses competing risks (`simulate_interval_cr()` from the package tests, 400 subjects).
  - The event type depends on `T` and `x`; `y` also depends on the event type.
- `summarize.R`: bias, empirical SD, mean SE and 95% coverage, written to `results/summary_*.csv`.
  - All replicates are in `results/replicates_main.csv` and `results/replicates_cr.csv`.

Methods:

| label | fit |
|---|---|
| `em_cc` | `fitBJM()` default: exact EM, detected subjects only |
| `sem_cc` | `method = "sem"` (stochastic EM + multiple imputation), detected subjects only |
| `em_all` | exact EM, `include_right_censored = TRUE`, default event-time cap |
| `em_all_nocap` | exact EM, `include_right_censored = TRUE`, `event_time_cap = Inf` |
| `sem_all` | `method = "sem"`, `include_right_censored = TRUE` |

## Results: coefficient of `Tev` (truth −0.2), 100 replicates

| method | relative bias | empirical SD | mean SE | coverage |
|---|---|---|---|---|
| `em_cc` | −0.5% | 0.0164 | 0.0157 | 0.95 |
| `sem_cc` | −0.5% | 0.0165 | 0.0158 | 0.96 |
| `em_all` | −20.7% | 0.0145 | 0.0124 | 0.12 |
| `em_all_nocap` | +0.6% | 0.0177 | 0.0098 | 0.70 |
| `sem_all` | +1.0% | 0.0185 | 0.0100 | 0.68 |

- The exact EM and the stochastic EM agree. The EM takes about 1 s per fit, the stochastic EM about 20 s.
- **With the right-censored subjects (`*_all`), the standard errors are about half the empirical SD.** This holds for both methods. What a right-censored subject says about the event-time effect rests on the survival model's tail beyond follow-up, and the fit treats that tail as known. Their estimates are not more precise either. This is why `include_right_censored = FALSE` is the default.
- **`em_all` is biased** because the default cap (the last follow-up) holds the event time constant beyond it. This DGP's biomarker keeps changing with `T` there, so the capped model is misspecified.

Competing risks (`em_cc`, 150 replicates): every coefficient's relative bias was below 1.5%.
- Longitudinal coverage: `Tev` 0.95, `type` 0.95, `x` 0.98, `year` 0.91.
- Event-type model coverage: 0.93–0.97.

See `results/summary_main.csv` and `results/summary_cr.csv`.
