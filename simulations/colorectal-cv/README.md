# Cross-validation of `fitBJM()` for recurrent events on colorectal cancer data

Kept outside the package build (see `.Rbuildignore`). The data are
`colorectal` and `colorectalLongi` from the `frailtypack` package (GPL >= 2):
a random subsample of 150 patients of the FFCD 2000-05 trial, with new
lesions (recurrent), death (terminal) and the tumor size (Box-Cox
transformed sum of the target lesions' longest diameters). They are not
copied into BJM; `run.R` loads them from `frailtypack`.

- `run.R` -- repeated 5-fold cross-validation by patient (folds drawn with
  `set.seed(100 + repetition)`). Episodes from `buildRecurrentEpisodes()`
  (a new lesion starts the next episode at once), survival sub-model
  `Surv(gap, event_any) ~ who.PS + episode`, event type
  `event_type ~ gap + who.PS + episode`, tumor size
  `~ time_in_episode + gap + gap:time_in_episode + episode + event_type`
  with a random intercept and slope per episode. (Without `event_type`,
  which an earlier version left out, new lesions and their number were
  predicted much worse; adding `event_type:time_in_episode` as well changed
  nothing.) At 0, 3 and 6 months into each episode,
  every test episode still open and with its outcome known 6 months later
  (an episode censored within the window is left out) gets the predicted
  risk of a new lesion, of death and of either within 6 months. Methods:
  - `bjm`: `predict()` on the `fitBJM()` fit, from the tumor sizes measured in
    the episode up to the landmark;
  - `surv`: the same fit without the tumor sizes (the survival and
    event-type sub-models alone);
  - `lr`: logistic regressions of each outcome on the last tumor size,
    the landmark, `who.PS` and `episode`, fit to the training episodes at
    the three landmarks;
  - `frail`: `fitBJM()` with `+ frailty(id)` in the survival sub-model,
    and `shared`: also with `frailty_score` in the tumor size model; both
    predict after `updateFrailty()` with the test patient's episodes before
    the one predicted for.
  `Rscript run.R <repetitions> <output directory> [data directory]`
- `summarize.R` -- per repetition (the three landmarks pooled): AUC, Brier
  score, calibration slope, mean predicted risk and observed rate; their
  mean and standard deviation over the repetitions; and patient-bootstrap
  intervals of the AUC differences (BJM against `surv` and `lr`, and the
  two frailty versions against BJM). `Rscript summarize.R <output directory>`
- `count.R` -- the same folds for `predict(type = "recurrent_count")`: at 0
  and 3 months into each open episode whose next year is fully observed,
  the number of new lesions in that year (200 paths per episode), for BJM,
  `frail` and `shared`, against Poisson regressions of the count on the
  last tumor size, the landmark, `who.PS` and `episode` (`pois`) and also
  the previous gap (`poish`). `Rscript count.R <repetitions> <output directory> [data directory]`
- `summarize_count.R` -- mean count, calibration slope of the expected
  count, AUC for 1 or more and 2 or more new lesions and for death, and
  patient-bootstrap intervals of the differences.
  `Rscript summarize_count.R <output directory>`
- `results/count_*.csv` -- 20 repetitions of `count.R`.
- `results/by_repetition.csv`, `results/summary.csv`,
  `results/auc_differences.csv` -- 20 repetitions x 5 folds (the
  predictions themselves are not kept).
