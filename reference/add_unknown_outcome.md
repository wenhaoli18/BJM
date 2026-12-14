# Add the outcome columns a patient being predicted does not have yet

A patient being predicted has not had the event yet: an absent
event-time column (and, with competing risks, event-type column) is
added as unknown (`NA`). Used by
[`predict()`](https://rdrr.io/r/stats/predict.html) and, given a
[`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fit, by
[`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
and
[`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md).

## Usage

``` r
add_unknown_outcome(newdata, survival_fit_all, M)
```

## Arguments

- newdata:

  One data frame, or a list with one per biomarker.

- survival_fit_all:

  The survival sub-model.

- M:

  The number of biomarkers: a single data frame is used for each.

## Value

A list of `M` data frames (anything else unchanged, for the prediction
function's own checks to report).
