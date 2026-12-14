# Package index

## Fit the model and predict

Fit the backward joint model, with every subject (the censored included)
in the longitudinal sub-model, to right- or interval-censored event
times, and make dynamic predictions with the fit.

- [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) :
  Fit the backward joint model
- [`predict(`*`<fitBJM>`*`)`](https://wenhaoli18.github.io/BJM/reference/predict.fitBJM.md)
  : Dynamic prediction from a fitted backward joint model

## Sub-models

Fit the survival and longitudinal sub-models one at a time.

- [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  : Fit the survival sub-model
- [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  : Fit a multivariate longitudinal sub-model

## More prediction

Simulate whole future trajectories and event times, and build event-time
bases for the longitudinal formulas.

- [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md)
  : Simulate future trajectories from the backward joint model
- [`backwardTimeBasis()`](https://wenhaoli18.github.io/BJM/reference/backwardTimeBasis.md)
  : Add a backward-time basis to longitudinal sub-model formulas

## Censored subjects and long-term prediction (experimental)

Borrow the survival tail from an external cohort, for predictions (such
as predict(type = “event_time_distribution”)) that reach beyond the
follow-up.

- [`survivalSubExternal()`](https://wenhaoli18.github.io/BJM/reference/survivalSubExternal.md)
  : Survival sub-model that borrows a long-term tail from an external
  cohort

## Recurrent events (experimental)

Reshape recurrent-event data for the gap-time extension of the backward
joint model, model a patient-level frailty, and predict the number of
recurrences.

- [`buildRecurrentEpisodes()`](https://wenhaoli18.github.io/BJM/reference/buildRecurrentEpisodes.md)
  : Reshape recurrent-event data into gap-time episodes for the backward
  joint model
- [`updateFrailty()`](https://wenhaoli18.github.io/BJM/reference/updateFrailty.md)
  : Condition a frailty survival sub-model on each patient's earlier
  episodes
- [`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md)
  : Predict the number of recurrent events in a window, by rolling
  episodes forward

## Transport to a new population (experimental)

Adapt the survival sub-model to a population with different event rates,
keeping the longitudinal sub-model, with or without target outcomes.

- [`transportBJM()`](https://wenhaoli18.github.io/BJM/reference/transportBJM.md)
  : Transport a fitted backward joint model to a new population

## Missing data imputation

Impute missing longitudinal biomarker values and pool sub-model fits
across imputations.

- [`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md)
  : Impute missing longitudinal biomarker values
- [`poolLongitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/poolLongitudinalSub.md)
  : Pool longitudinal sub-model fits across multiple imputations with
  Rubin's rules

## Plots

Visualize predictions, observed longitudinal trajectories and event
outcomes, and predictive performance. plot() of a fitted sub-model, of
predictLongitudinal() or of simulateTrajectory() draws diagnostics or
the predictions; see the plotting article.

- [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
  : Plot risk and future biomarker predictions across a horizon sweep
- [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
  : Plot predicted risk across a sweep of landmark times
- [`cmtPlot()`](https://wenhaoli18.github.io/BJM/reference/cmtPlot.md) :
  Plot conditional mean trajectories (CMT)
- [`spaghettiPlot()`](https://wenhaoli18.github.io/BJM/reference/spaghettiPlot.md)
  : Plot individual longitudinal trajectories (spaghetti plot)
- [`cifPlot()`](https://wenhaoli18.github.io/BJM/reference/cifPlot.md) :
  Plot cumulative incidence functions
- [`performancePlot()`](https://wenhaoli18.github.io/BJM/reference/performancePlot.md)
  : Plot predictive performance across landmark times
- [`calibrationPlot()`](https://wenhaoli18.github.io/BJM/reference/calibrationPlot.md)
  : Plot calibration of dynamic risk predictions

## Data

- [`pbc3`](https://wenhaoli18.github.io/BJM/reference/pbc3.md) : Mayo
  Clinic primary biliary cirrhosis data used as example code
