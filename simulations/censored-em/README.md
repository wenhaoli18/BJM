# Simulation study for `fitBJM(method = "em")`

Kept outside the package build (see `.Rbuildignore`).

- `dgm.R` -- data-generating model: a *forward* shared-random-effects joint
  model (biomarker `y = a_i + c_i s + e`, hazard `0.06 exp(0.5 x + 0.8 m_i(t))`),
  so the backward model's `f(Y | T)` is only an approximation; and each test
  patient's true risk `P(T <= s + w | T > s, Y(<= s), x)` by importance
  sampling over the random effects.
- `run.R` -- one replicate: 500 training subjects censored uniformly on (2, 6)
  (about 60% censored), visits every 6 months; 800 uncensored test patients;
  2-year risk at landmarks 1, 2, 3. `Rscript run.R <seed> em_ns,cc_lin,...`
- `results/replicates.csv`, `results/summary.csv` -- seeds 1-12 (`cc_exp5`
  and the `sem_*` methods: the 9 seeds 1-3, 5-7, 9-11).

## Results (12 replicates)

PT = mean predicted / mean true risk; cor = correlation with the true risk.

| method | L=1 PT | L=2 PT | L=3 PT | L=3 cor | L=3 calibration slope |
|---|---|---|---|---|---|
| `cc_lin` (usual fit: events only, linear in T) | 1.20 | 1.27 | 1.40 | 0.68 | 0.80 |
| `cc_exp5` (events only, `exp(-T/5)`; 9 seeds) | 1.03 | 1.02 | 1.07 | 0.66 | 1.03 |
| `em_lin` (exact EM, `years` linear, capped automatically) | 1.04 | 1.06 | 1.08 | 0.92 | 1.27 |
| `em_ns` (exact EM, natural spline) | 1.04 | 1.04 | 1.07 | 0.97 | 1.14 |
| `known_linc` (true T revealed, linear) | 1.03 | 1.06 | 1.09 | 0.96 | 1.21 |
| `known_ns` (true T revealed, natural spline) | 1.04 | 1.04 | 1.06 | 0.99 | 1.03 |

Paired difference in PT, EM minus revealed-T (mean +/- SE over seeds):
linear -0.001 to -0.014 (+/- 0.002-0.003); spline -0.001 to +0.003 (+/- 0.002-0.006).
The bias from censoring is gone; the remaining miscalibration is the same
with the true event times, i.e. it comes from the form of `f(Y | T)`. The EM
fit took about 2 s (stochastic EM: about 35 s).

A bounded event-time effect corrects the mean of the events-only fit too
(`cc_exp5`), but not its individual risks: RMSE 0.075, 0.119, 0.174 at the
three landmarks, against 0.044-0.050, 0.048-0.063, 0.071-0.126 for the EM fits.
