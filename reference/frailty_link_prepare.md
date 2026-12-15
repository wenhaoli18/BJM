# Check that a frailty-linked longitudinal sub-model meets its survival sub-model

For
[`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
and
[`predictRecurrentCount()`](https://wenhaoli18.github.io/BJM/reference/predictRecurrentCount.md):
a longitudinal sub-model fit with `frailty_score` (by
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) or
`longitudinalSub(frailty = )`) must be used with a survival sub-model
that has the same frailty (grouping variable); a different variance
\\\theta\\ is warned about. Then the frailty-score column of the
prediction data is set to 0: the prediction integrates over the frailty
instead.

## Usage

``` r
frailty_link_prepare(data_list, long_fit_all, survival_fit_all)
```

## Value

`data_list`, with the column set.
